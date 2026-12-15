# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Search orchestration: problem set-up, search plan (manual / black box),
parallel Monte Carlo and grid runs, and the store of cell proposals."""
from dataclasses import dataclass
import math
import os
import sys
import time
from typing import List, Optional

import numpy as np

from . import crystal as C
from . import kernels as K

DELTAB = 0.02      # Angstrom, amplitude of the local refinement moves
DELTAD = 0.20      # degrees
ESCAPE = 0.15      # probability of keeping a non-improving move
RP2MAX = 0.15      # max Rp on indexed peaks for keeping a cell
TAB_BINS = 4096
SOL_BUFFER = 64    # solutions kept per chain and per epoch


# ---------------------------------------------------------------------------
#  Problem: everything derived from the peak list
# ---------------------------------------------------------------------------
class Problem:
    def __init__(self, inp):
        self.inp = inp
        self.lam = inp.wavelength
        self.tto = np.ascontiguousarray(inp.tth, dtype=np.float64)
        self.iobs = np.ascontiguousarray(inp.intensity, dtype=np.float64)
        self.width = np.ascontiguousarray(inp.width, dtype=np.float64)
        self.w2 = self.width / 2.0
        self.n = len(self.tto)
        self.sumi = float(self.iobs.sum())
        self.d = self.lam / (2.0 * np.sin(np.radians(self.tto / 2.0)))
        self.qobs = 1.0 / self.d ** 2
        dmin = self.d[-1] - DELTAB
        self.qcut = 1.0 / dmin ** 2
        self.dmax = [self.d[i] + 2 * DELTAB if i < self.n else self.d[-1]
                     for i in range(3)]
        self.nind = inp.nind
        self.nmax = self.n - inp.nind
        self.maxkeep = 10 * self.n
        lo = np.maximum(self.tto - self.w2, 1e-6)
        hi = np.minimum(self.tto + self.w2, 179.999)
        self.qlo = C.q_from_two_theta(lo, self.lam)
        self.qhi = C.q_from_two_theta(hi, self.lam)
        tt = np.radians(self.tto)
        dq = 2.0 * np.sin(tt) * math.pi / (180.0 * self.lam ** 2)
        self.wobs = 1.0 / dq ** 2
        self.wobs /= self.wobs.mean()
        self._build_table()

    def _build_table(self):
        m = TAB_BINS
        self.tab_scale = m / self.qcut
        first = np.full(m, self.n, dtype=np.int64)
        last = np.full(m, -1, dtype=np.int64)
        for j in range(self.n):
            b0 = max(0, int(self.qlo[j] * self.tab_scale))
            b1 = min(int(self.qhi[j] * self.tab_scale), m - 1)
            if b0 > m - 1:
                continue
            first[b0:b1 + 1] = np.minimum(first[b0:b1 + 1], j)
            last[b0:b1 + 1] = np.maximum(last[b0:b1 + 1], j)
        self.tab_lo = np.where(last >= 0, first, 0).astype(np.int64)
        self.tab_hi = np.where(last >= 0, last + 1, 0).astype(np.int64)

    def kernel_args(self):
        return (self.qcut, self.maxkeep, self.tab_lo, self.tab_hi,
                self.tab_scale, self.qlo, self.qhi, self.tto, self.w2,
                self.iobs, self.sumi, self.lam, self.qobs, self.wobs)


# ---------------------------------------------------------------------------
#  Search plan
# ---------------------------------------------------------------------------
@dataclass
class Stage:
    sysid: int
    method: str                 # 'mc' or 'grid'
    pmin: np.ndarray
    pmax: np.ndarray
    vmin: float
    vmax: float
    ntests: float = 0.0         # MC events per run
    nruns: int = 1
    steps: Optional[np.ndarray] = None   # grid steps
    label: str = ''


def _box(sysid, a, b, c, al, be, ga):
    """Parameter box (pmin, pmax) for a system from per-cell-parameter
    ranges given as (lo, hi) tuples."""
    if sysid == K.CUBIC:
        sel = [a]
    elif sysid in (K.HEXAGONAL, K.RHOMBOHEDRAL, K.TETRAGONAL):
        sel = [a, c]
    elif sysid == K.ORTHORHOMBIC:
        sel = [a, b, c]
    elif sysid == K.MONOCLINIC:
        sel = [a, b, c, be]
    else:
        sel = [a, b, c, al, be, ga]
    return (np.array([s[0] for s in sel], dtype=float),
            np.array([s[1] for s in sel], dtype=float))


def build_plan(inp, prob):
    """Translate the McMaille control parameters into a list of stages."""
    stages = []
    wanted = set(inp.systems)
    systems = [x for x in C.SEARCH_ORDER if x in wanted]

    d1, d2, d3 = prob.dmax
    if inp.blackbox:
        for s in systems:
            stages.extend(_blackbox_mc(s, d1, d2, d3))
        if inp.blackbox_grid:
            for s in systems:
                if s != K.TRICLINIC:
                    stages.append(_blackbox_grid(s, d1, d2, d3, inp))
        return stages

    # ---- manual mode ----
    if inp.limits is not None:
        L = inp.limits
        rng = [(L[0], L[1]), (L[2], L[3]), (L[4], L[5]),
               (L[6], L[7]), (L[8], L[9]), (L[10], L[11])]
        tri_ang = rng[3:]
        mono_beta = rng[4]
    else:
        rng = [(inp.pmin, inp.pmax)] * 3
        tri_ang = [(60.0, 120.0)] * 3
        mono_beta = (90.0, 120.0)
    scale = {K.CUBIC: 1, K.HEXAGONAL: 20, K.RHOMBOHEDRAL: 20,
             K.TETRAGONAL: 20, K.ORTHORHOMBIC: 400, K.MONOCLINIC: 8000,
             K.TRICLINIC: 160000}
    for s in systems:
        a, b, c = rng[0], rng[1], rng[2]
        al, be, ga = tri_ang
        if s == K.MONOCLINIC:
            be = mono_beta
        pmin, pmax = _box(s, a, b, c, al, be, ga)
        if inp.ngrid in (0, 2):
            nt = inp.ntests * (scale[s] if inp.ntests_scaled else 1)
            stages.append(Stage(s, 'mc', pmin, pmax, inp.vmin, inp.vmax,
                                ntests=nt, nruns=inp.nruns))
    if inp.ngrid in (1, 2):
        for s in systems:
            if s == K.TRICLINIC:
                continue                      # not implemented (too long)
            a, b, c = rng[0], rng[1], rng[2]
            al, be, ga = tri_ang
            if s == K.MONOCLINIC:
                be = mono_beta
            pmin, pmax = _box(s, a, b, c, al, be, ga)
            steps = np.array([inp.sang if K.is_angle(s, i) else inp.spar
                              for i in range(len(pmin))])
            stages.append(Stage(s, 'grid', pmin, pmax, inp.vmin, inp.vmax,
                                steps=steps))
    return stages


def _blackbox_mc(s, d1, d2, d3):
    """Black box (NGRID=3) parameters, as in McMaille 4.00."""
    out = []
    if s == K.CUBIC:
        pmin, pmax = d1 * 0.9, d1 * 3.1
        vmin, vmax = pmin ** 3, pmax ** 3
        nt = min((vmax - vmin) * 0.5, 10000.0)
        out.append(Stage(s, 'mc', np.array([pmin]), np.array([pmax]),
                         vmin, vmax, ntests=nt, nruns=1))
    elif s in (K.HEXAGONAL, K.RHOMBOHEDRAL):
        pmax = 60.0 if s == K.RHOMBOHEDRAL else 30.0
        cmax = min(d1 * (6.1 if s == K.RHOMBOHEDRAL else 3.1), pmax)
        amax = min(d1 * 2.1, pmax)
        vmax = min(amax * amax * cmax, 4000.0)
        out.append(Stage(s, 'mc', np.array([2.0, 2.0]),
                         np.array([amax, cmax]), 8.0, vmax,
                         ntests=vmax * 5.0, nruns=10))
    elif s == K.TETRAGONAL:
        cmax = min(d1 * 4.1, 30.0)
        amax = min(d1 * 2.1, 30.0)
        vmax = min(amax * amax * cmax, 4000.0)
        out.append(Stage(s, 'mc', np.array([2.0, 2.0]),
                         np.array([amax, cmax]), 8.0, vmax,
                         ntests=vmax * 5.0, nruns=10))
    else:
        if s == K.ORTHORHOMBIC:
            pma = [min(d * 2.1, 20.0) for d in (d1, d2, d3)]
            vtop, shell, per, nruns = min(np.prod(pma), 3000.0), 500.0, 20.0, 10
            pmin, pmax = np.full(3, 2.0), np.array(pma)
        elif s == K.MONOCLINIC:
            pma = [min(d1 * 2.1, 20.0), min(d1 * 2.1, 20.0), min(d2 * 2.1, 20.0)]
            vtop, shell, per, nruns = min(np.prod(pma), 3000.0), 500.0, 200.0, 20
            pmin = np.array([2.0, 2.0, 2.0, 90.0])
            pmax = np.array(pma + [120.0])
        else:
            pma = [min(d * 1.5, 20.0) for d in (d1, d2, d3)]
            vtop, shell, per, nruns = min(np.prod(pma), 2000.0), 250.0, 4000.0, 20
            pmin = np.array([2.0, 2.0, 2.0, 60.0, 60.0, 60.0])
            pmax = np.array(pma + [120.0, 120.0, 120.0])
        lo = 8.0
        k = 0
        while True:
            hi = min((k + 1) * shell, vtop)
            if k > 0 and vtop <= k * shell:
                break
            out.append(Stage(s, 'mc', pmin.copy(), pmax.copy(), lo, hi,
                             ntests=(hi - lo) * per, nruns=nruns,
                             label='V %g-%g' % (lo, hi)))
            lo = (k + 1) * shell
            k += 1
            if hi >= vtop:
                break
    return out


def _blackbox_grid(s, d1, d2, d3, inp):
    if s == K.CUBIC:
        pmin, pmax = np.array([2.0]), np.array([d1 * 3.1])
        vmax = pmax[0] ** 3
    elif s in (K.HEXAGONAL, K.RHOMBOHEDRAL):
        amax, cmax = min(d1 * 2.1, 30.0), min(d1 * 6.1, 30.0)
        pmin, pmax = np.array([2.0, 2.0]), np.array([amax, cmax])
        vmax = min(amax * amax * cmax, 4000.0)
    elif s == K.TETRAGONAL:
        amax, cmax = min(d1 * 2.1, 30.0), min(d1 * 4.0, 30.0)
        pmin, pmax = np.array([2.0, 2.0]), np.array([amax, cmax])
        vmax = min(amax * amax * cmax, 4000.0)
    elif s == K.ORTHORHOMBIC:
        pma = [min(d * 2.1, 20.0) for d in (d1, d2, d3)]
        pmin, pmax = np.full(3, 2.0), np.array(pma)
        vmax = min(np.prod(pma), 2000.0)
    else:
        pma = [min(d1 * 2.1, 20.0), min(d1 * 2.1, 20.0), min(d2 * 2.1, 20.0)]
        pmin, pmax = np.array([2.0, 2.0, 2.0, 90.0]), np.array(pma + [120.0])
        vmax = min(np.prod(pma), 2000.0)
    steps = np.array([inp.sang if K.is_angle(s, i) else inp.spar
                      for i in range(len(pmin))])
    return Stage(s, 'grid', pmin, pmax, 8.0, vmax, steps=steps)


# ---------------------------------------------------------------------------
#  Cell proposals
# ---------------------------------------------------------------------------
@dataclass(eq=False)
class Solution:
    sysid: int
    cell: np.ndarray            # conventional cell after reduction
    centring: str
    volume: float
    rp: float                   # Rp after Monte Carlo refinement (wide W)
    rp2: float                  # Rp on indexed peaks only
    nind: int                   # peaks indexed with the full window
    raw_params: np.ndarray      # refined parameters as found by the search
    key: Optional[np.ndarray] = None     # reduced primitive lattice
    raw_sysid: int = 0          # system of the search that found it
    nsol: int = 1
    stage: str = ''
    found_at: float = 0.0
    analysis: Optional[dict] = None


class SolutionStore:
    def __init__(self, prob, max_solutions=50000):
        self.prob = prob
        self.solutions: List[Solution] = []
        self.max_solutions = max_solutions
        self.full = False
        self.igt = {}
        self.characterizer = None    # set by the driver (analysis module)
        self._raw = {}               # raw parameters -> solution (fast lookup)
        self._keys = {}              # lattice keys -> solution

    @staticmethod
    def same_lattice(s, t):
        """Same crystal system and same lattice, whatever the setting
        (compared through the reduced primitive cell)."""
        return s.sysid == t.sysid and C.same_key(s.key, t.key)

    # Proposals are indexed in buckets of log(volume) so that duplicate
    # look-ups cost O(1) whatever the number of stored cells.
    _VBIN = math.log(1.0 + 1.0 / 300.0)

    def _bucket(self, v):
        return int(math.floor(math.log(max(v, 1e-9)) / self._VBIN))

    def _index(self, table, sid, vec, sol, volume):
        d = table.setdefault(sid, {})
        d.setdefault(self._bucket(volume), []).append((np.asarray(vec, float), sol))

    def _near(self, table, sid, volume):
        d = table.get(sid)
        if not d:
            return
        b = self._bucket(volume)
        for bb in (b - 1, b, b + 1):
            for item in d.get(bb, ()):
                yield item

    def find_raw(self, sysid, p, volume):
        for vec, sol in self._near(self._raw, sysid, volume):
            if len(vec) == len(p) and np.all(np.abs(vec - p) <= 2e-4 * np.abs(p)):
                return sol
        return None

    def find_lattice(self, sysid, key):
        for vec, sol in self._near(self._keys, sysid, key[3]):
            if (np.all(np.abs(vec[:3] - key[:3]) <= key[:3] / 500.0)
                    and abs(vec[3] - key[3]) <= key[3] / 300.0):
                return sol
        return None

    def add(self, sysid, p, rp, rp2, ni, stage_label, t):
        """Insert a raw refined proposal.  Returns (solution, is_new).

        During the search, proposals are compared through a cheap key
        (sorted cell lengths and volume of the cell as found).  The full
        characterisation (supercell reduction, Bravais lattice, reduced
        cell) is done later, only for the proposals that are analysed."""
        cell = C.params_to_cell(sysid, p)
        vol = C.volume(cell)
        dup = self.find_raw(sysid, p, vol)
        if dup is not None:
            dup.nsol += 1
            if rp < dup.rp:
                dup.rp, dup.rp2, dup.nind = rp, rp2, ni
            return dup, False
        key = np.array(sorted(cell[:3]) + [vol])
        s = self.find_lattice(sysid, key)
        if s is not None:
            s.nsol += 1
            if rp < s.rp:
                s.rp, s.rp2, s.nind = rp, rp2, ni
                s.raw_params = p.copy()
                s.cell, s.volume = cell, C.volume(cell)
                # the new parameters may be another setting: characterise again
                s.sysid, s.raw_sysid = sysid, sysid
                s.centring = 'R' if sysid == K.RHOMBOHEDRAL else 'P'
                s.characterized = False
            self._index(self._raw, sysid, p, s, vol)
            return s, False
        if len(self.solutions) >= self.max_solutions:
            self.full = True
            return None, False
        sol = Solution(sysid, cell, 'R' if sysid == K.RHOMBOHEDRAL else 'P',
                       C.volume(cell), rp, rp2, ni, p.copy(), key=key,
                       raw_sysid=sysid, stage=stage_label, found_at=t)
        sol.characterized = False
        self.solutions.append(sol)
        self._index(self._raw, sysid, p, sol, vol)
        self._index(self._keys, sysid, key, sol, vol)
        return sol, True

    def characterize(self, sol):
        if getattr(sol, 'characterized', True):
            return
        sysid, cell, centring = self.characterizer(sol.raw_sysid, sol.raw_params)
        sol.sysid, sol.cell, sol.centring = sysid, cell, centring
        sol.volume = C.volume(cell)
        sol.key = C.lattice_key(cell, centring)
        sol.characterized = True


# ---------------------------------------------------------------------------
#  Runner
# ---------------------------------------------------------------------------
@dataclass
class Options:
    threads: int = 0
    chains: int = 0
    seed: Optional[int] = None
    refine: str = 'lsq'              # 'lsq' (default) or 'mc' (original)
    polish_fraction: float = 0.10
    refine_margin: Optional[int] = None   # None = per-system default
    hkl_source: str = 'box'          # 'box' (default) or 'files'
    hkl_dir: Optional[str] = None
    nsol_stop: int = 5
    time_limit: float = 0.0          # seconds, 0 = none
    quiet: bool = False
    epoch_seconds: float = 1.5
    wavelength_esd: float = 0.0      # A, systematic, reported separately


@dataclass
class StageReport:
    stage: Stage
    runs_done: int = 0
    trials: int = 0
    refined: int = 0
    seconds: float = 0.0
    new_solutions: int = 0
    best_rp: float = 1.0
    stopped: str = ''
    nhkl: int = 0


class Searcher:
    def __init__(self, inp, prob, store, opts, log, on_message=None):
        self.on_message = on_message      # callback(kind, text), kind = 'line'/'progress'
        self._live_stop = None            # stop flag array of the running kernel
        self.stop_requested = False
        self.inp = inp
        self.prob = prob
        self.store = store
        self.opts = opts
        self.log = log
        self.seedseq = np.random.SeedSequence(opts.seed)
        self.t0 = time.time()
        self.interrupted = False
        self.interesting = False
        self.reports: List[StageReport] = []
        self.rmax_sys = {}
        self.tty = sys.stdout.isatty() and not opts.quiet

    # ---------------- helpers ----------------
    def _out(self, msg=''):
        if not self.opts.quiet:
            if self.tty:
                sys.stdout.write('\r' + ' ' * 79 + '\r')
            print(msg, flush=True)
        self.log.append(msg)
        if self.on_message is not None:
            self.on_message('line', msg)

    def _progress(self, msg):
        if self.tty:
            sys.stdout.write('\r' + msg[:79].ljust(79))
            sys.stdout.flush()
        if self.on_message is not None:
            self.on_message('progress', msg.strip())

    def request_stop(self):
        """Stop the search as soon as possible (thread safe): the running
        kernel sees the flag within its current trial."""
        self.stop_requested = True
        st = self._live_stop
        if st is not None:
            st[0] = 2

    def _time_left(self):
        if self.opts.time_limit <= 0:
            return True
        return time.time() - self.t0 < self.opts.time_limit

    def _hkl(self, stage):
        if self.opts.hkl_source == 'files':
            hkl_dir = self.opts.hkl_dir
            if hkl_dir is None:
                cand = os.path.dirname(os.path.abspath(self.inp.path))
                if os.path.exists(os.path.join(cand, C.SYSTEMS[stage.sysid]['hklfile'])):
                    hkl_dir = cand
            return C.file_hkl_list(stage.sysid, self.prob.n, hkl_dir)
        cap = C.nhkl_cap(stage.sysid, self.prob.n)
        return C.box_hkl_list(stage.sysid, stage.pmin, stage.pmax,
                              self.prob.qcut, cap)

    def _rng_states(self, n):
        ss = self.seedseq.spawn(1)[0]
        st = ss.generate_state(n, dtype=np.uint64)
        st[st == 0] = np.uint64(0x9E3779B97F4A7C15)
        return st.astype(np.uint64)

    def _init_chains(self, stage, nch, rng):
        sysid = stage.sysid
        npar = len(stage.pmin)
        out = np.empty((nch, npar))
        got = 0
        for _ in range(200):
            m = 4096
            p = stage.pmin + (stage.pmax - stage.pmin) * rng.random((m, npar))
            cells = np.array([C.params_to_cell(sysid, x) for x in p])
            ca, cb, cg = (np.cos(np.radians(cells[:, i])) for i in (3, 4, 5))
            t = 1 - ca ** 2 - cb ** 2 - cg ** 2 + 2 * ca * cb * cg
            v = np.where(t > 0, cells[:, 0] * cells[:, 1] * cells[:, 2]
                         * np.sqrt(np.abs(t)), -1)
            ok = np.where((v >= stage.vmin) & (v <= stage.vmax))[0]
            take = ok[:nch - got]
            out[got:got + len(take)] = p[take]
            got += len(take)
            if got >= nch:
                return out
        return None

    def _rmax(self, sysid):
        return self.rmax_sys.get(sysid, self.inp.rmax)

    # With least-squares refinement it pays to refine also proposals that
    # index a few peaks fewer than N - Nind: if enough of their assignments
    # are right, the least squares pull them to the solution (wider basin of
    # attraction, most useful with many parameters).
    DEFAULT_MARGIN = {K.CUBIC: 1, K.HEXAGONAL: 1, K.RHOMBOHEDRAL: 1,
                      K.TETRAGONAL: 1, K.ORTHORHOMBIC: 2, K.MONOCLINIC: 3,
                      K.TRICLINIC: 5}

    def _margin(self, sysid):
        if self.opts.refine_margin is not None:
            return self.opts.refine_margin
        return 0 if self.opts.refine == 'mc' else self.DEFAULT_MARGIN[sysid]

    def _harvest(self, stage, rep, sol_p, sol_rp, sol_rp2, sol_ni, sol_n,
                 run_hits, tried_total):
        best_new = None
        nsol_trigger = False
        sysid = stage.sysid
        t = time.time() - self.t0
        for ch in range(sol_n.shape[0]):
            for s in range(sol_n[ch]):
                p = sol_p[ch, s].copy()
                if sysid == K.MONOCLINIC and p[3] < 90.0:
                    p[3] = 180.0 - p[3]
                sol, is_new = self.store.add(sysid, p, float(sol_rp[ch, s]),
                                             float(sol_rp2[ch, s]),
                                             int(sol_ni[ch, s]),
                                             self._stage_name(stage), t)
                if sol is None:
                    continue
                key = id(sol)
                run_hits[key] = run_hits.get(key, 0) + 1
                if self.opts.nsol_stop > 0 and sol.nsol > self.opts.nsol_stop:
                    nsol_trigger = True
                self._dynamic_rmax(sysid, tried_total)
                if is_new:
                    rep.new_solutions += 1
                if sol.rp < rep.best_rp:
                    rep.best_rp = sol.rp
                    best_new = sol
            sol_n[ch] = 0
        return best_new, nsol_trigger

    def _dynamic_rmax(self, sysid, tried):
        """Rmax given negative: decrease it by 5% when too many cells are
        kept (NTRIED/NSOL below the McMaille ratios), never below 0.20."""
        if not self.inp.rmax_dynamic:
            return
        igt = self.store.igt.get(sysid, 0) + 1
        self.store.igt[sysid] = igt
        r = self._rmax(sysid)
        if igt > 50 and tried / igt < C.SYSTEMS[sysid]['rp_ratio'] and r > 0.2:
            r *= 0.95
            self.rmax_sys[sysid] = r
            self._out('   Rmax reduced by 5%%, now Rmax = %.4f' % r)

    def _stage_name(self, stage):
        name = C.SYSTEMS[stage.sysid]['name']
        return '%s %s%s' % (name, stage.method.upper(),
                            (' [%s]' % stage.label) if stage.label else '')

    def _print_header(self, stage):
        info = C.SYSTEMS[stage.sysid]
        box = '  '.join('%s %.4g-%.4g' % (nm, lo, hi) for nm, lo, hi in
                        zip(info['pnames'], stage.pmin, stage.pmax))
        if stage.method == 'mc':
            what = '%s MC events x %d run(s)' % (_fmt_big(stage.ntests), stage.nruns)
        else:
            what = 'grid steps %s' % ', '.join('%g' % s for s in stage.steps)
        self._out('')
        self._out('%s -- %s' % (self._stage_name(stage), what))
        self._out('   box: %s   V %.1f-%.1f A^3' % (box, stage.vmin, stage.vmax))

    def _print_solution(self, sol):
        self.store.characterize(sol)
        c = sol.cell
        self._out('   new best  Rp=%.4f  %s  V=%9.2f  %s  unindexed=%d'
                  % (sol.rp, _fmt_cell(sol.sysid, c), sol.volume, sol.centring,
                     self.prob.n - sol.nind))

    # ---------------- main entry ----------------
    def run(self, stages):
        hit = None          # (system, symmetry level) of an Rp < Rmin result
        for stage in stages:
            if self.stop_requested:
                self.interrupted = True
            if self.interrupted or self.store.full:
                break
            if self.interesting:
                if not self.inp.blackbox:
                    break                       # McMaille: stop everything
                if hit is None:
                    hit = (self.reports[-1].stage.sysid,
                           C.SYSTEMS[self.reports[-1].stage.sysid]['sym_factor'])
                # black box: only finish the systems of equal or higher
                # symmetry (e.g. rhombohedral after hexagonal)
                if stage.sysid == hit[0] or \
                        C.SYSTEMS[stage.sysid]['sym_factor'] < hit[1]:
                    continue
                self.interesting = False
            if not self._time_left():
                self._out('Time limit reached: remaining searches skipped.')
                break
            rep = StageReport(stage)
            self.reports.append(rep)
            self._print_header(stage)
            t1 = time.time()
            try:
                if stage.method == 'mc':
                    self._run_mc(stage, rep)
                else:
                    self._run_grid(stage, rep)
            except KeyboardInterrupt:
                self.interrupted = True
                rep.stopped = 'interrupted by user'
                self._out('   interrupted by user (Ctrl-C): saving results...')
            if self.stop_requested and not self.interrupted:
                self.interrupted = True
                rep.stopped = 'stopped by user'
                self._out('   stopped by user: saving results...')
            rep.seconds = time.time() - t1
            rate = rep.trials / rep.seconds if rep.seconds > 0 else 0.0
            self._out('   done: %s trials, %d refinements, %.1f s (%s/s), '
                      '%d new cell(s)%s'
                      % (_fmt_big(rep.trials), rep.refined, rep.seconds,
                         _fmt_big(rate), rep.new_solutions,
                         ('; ' + rep.stopped) if rep.stopped else ''))
        return self.reports

    def _common(self, stage):
        hkl = self._hkl(stage)
        X = C.design_matrix(stage.sysid, hkl)
        ncyc = C.SYSTEMS[stage.sysid]['ncyc']
        mode = 0 if self.opts.refine == 'mc' else 1
        npol = max(20, int(ncyc * self.opts.polish_fraction))
        return hkl, X, ncyc, mode, npol

    def _expected_lines(self, sysid, volume):
        """Approximate number of distinct line positions below the cut-off
        for a cell of the given volume (reciprocal sphere / Laue class)."""
        mult = {K.CUBIC: 48, K.HEXAGONAL: 24, K.RHOMBOHEDRAL: 12,
                K.TETRAGONAL: 16, K.ORTHORHOMBIC: 8, K.MONOCLINIC: 4,
                K.TRICLINIC: 2}[sysid]
        if sysid == K.RHOMBOHEDRAL:
            volume /= 3.0
        return 4.0 / 3.0 * math.pi * self.prob.qcut ** 1.5 * volume / mult

    def _run_mc(self, stage, rep):
        prob = self.prob
        sysid = stage.sysid
        if self._expected_lines(sysid, stage.vmin) > 2.0 * prob.maxkeep:
            rep.stopped = ('skipped: cells of this volume give more than %d lines'
                           % prob.maxkeep)
            return
        hkl, X, ncyc, mode, npol = self._common(stage)
        rep.nhkl = len(hkl)
        npar = len(stage.pmin)
        nth = _threads()
        nch = self.opts.chains or max(4, 4 * nth)
        rng = np.random.default_rng(self.seedseq.spawn(1)[0])
        stats = np.zeros((nch, 5), dtype=np.int64)
        stop = np.zeros(1, dtype=np.int64)
        sol_p = np.zeros((nch, SOL_BUFFER, npar))
        sol_rp = np.zeros((nch, SOL_BUFFER))
        sol_rp2 = np.zeros((nch, SOL_BUFFER))
        sol_ni = np.zeros((nch, SOL_BUFFER), dtype=np.int64)
        sol_n = np.zeros(nch, dtype=np.int64)
        self._live_stop = stop
        kargs = prob.kernel_args()
        for run in range(stage.nruns):
            if self.stop_requested:
                break
            if self.interrupted or self.interesting or self.store.full:
                break
            if not self._time_left():
                rep.stopped = 'time limit'
                break
            init = self._init_chains(stage, nch, rng)
            if init is None:
                rep.stopped = 'no cell of the box satisfies the volume limits'
                break
            cur = np.ascontiguousarray(init)
            old = cur.copy()
            rglob = np.ones(nch)
            nglob = np.zeros(nch, dtype=np.int64)
            states = self._rng_states(nch)
            budget = int(math.ceil(stage.ntests / nch))
            done = 0
            att0 = int(stats[:, 4].sum())
            tried0 = int(stats[:, 0].sum())
            per_epoch = max(50, min(2000, budget))
            run_hits = {}
            give_up = False
            aoff = np.zeros(nch, dtype=np.int64)
            qmc_u0 = float(rng.random()) if sysid == K.CUBIC else -1.0
            while done < budget:
                n_ep = min(per_epoch, budget - done)
                te = time.time()
                K.mc_epoch(sysid, X, len(hkl), *kargs,
                           stage.pmin, stage.pmax, stage.vmin, stage.vmax,
                           max(1, prob.nmax - self._margin(sysid)), prob.nind, self._rmax(sysid), RP2MAX,
                           self.inp.rmin, ESCAPE, mode, ncyc, npol,
                           DELTAB, DELTAD, cur, old, rglob, nglob, states,
                           n_ep, sol_p, sol_rp, sol_rp2, sol_ni, sol_n,
                           stats, stop, qmc_u0, aoff)
                dt = time.time() - te
                done += n_ep
                tried = int(stats[:, 0].sum())
                best, trig = self._harvest(stage, rep, sol_p, sol_rp, sol_rp2,
                                           sol_ni, sol_n, run_hits, tried)
                if best is not None:
                    self._print_solution(best)
                frac = done / budget
                self._progress('   run %d/%d %5.1f%%  %s trials  best Rp %s'
                               % (run + 1, stage.nruns, 100 * frac,
                                  _fmt_big(tried - tried0),
                                  ('%.4f' % rep.best_rp) if rep.best_rp < 1 else '-'))
                if stop[0] == 2 or self.stop_requested:
                    break
                if stop[0]:
                    self.interesting = True
                    rep.stopped = 'Rp < Rmin found (interesting result)'
                    self._out('   YOU HAVE FOUND AN INTERESTING RESULT: Rp < Rmin !')
                    break
                if trig:
                    rep.stopped = ('same cell found more than %d times'
                                   % self.opts.nsol_stop)
                    break
                if self.store.full:
                    rep.stopped = 'more than %d cells: stop' % self.store.max_solutions
                    break
                if not self._time_left():
                    rep.stopped = 'time limit'
                    break
                attempts = int(stats[:, 4].sum()) - att0
                if (attempts > 10 * stage.ntests + 1000 and
                        (tried - tried0) < attempts / 10) or \
                        (attempts > 2000 * nch and (tried - tried0) < attempts / 100):
                    rep.stopped = 'too many cells rejected (volume / reflections)'
                    give_up = True
                    break
                if dt < self.opts.epoch_seconds * 0.5:
                    per_epoch = int(per_epoch * 2)
                elif dt > self.opts.epoch_seconds * 2 and per_epoch > 100:
                    per_epoch = int(per_epoch / 2)
            rep.runs_done += 1
            if give_up:
                break
        rep.trials = int(stats[:, 0].sum())
        rep.refined = int(stats[:, 3].sum())

    def _run_grid(self, stage, rep):
        prob = self.prob
        sysid = stage.sysid
        hkl, X, ncyc, mode, npol = self._common(stage)
        rep.nhkl = len(hkl)
        npar = len(stage.pmin)
        counts = np.maximum(1, np.floor((stage.pmax - stage.pmin) /
                                        stage.steps + 1e-9).astype(np.int64) + 1)
        total = int(np.prod(counts))
        ordered = (sysid == K.ORTHORHOMBIC and np.allclose(stage.pmin, stage.pmin[0])
                   and np.allclose(stage.pmax, stage.pmax[0]))
        self._out('   %s grid points%s' % (_fmt_big(total),
                                         ' (a<=b<=c used)' if ordered else ''))
        nw = max(1, 4 * _threads())
        states = self._rng_states(nw)
        stats = np.zeros((nw, 5), dtype=np.int64)
        stop = np.zeros(1, dtype=np.int64)
        sol_p = np.zeros((nw, SOL_BUFFER, npar))
        sol_rp = np.zeros((nw, SOL_BUFFER))
        sol_rp2 = np.zeros((nw, SOL_BUFFER))
        sol_ni = np.zeros((nw, SOL_BUFFER), dtype=np.int64)
        sol_n = np.zeros(nw, dtype=np.int64)
        self._live_stop = stop
        kargs = prob.kernel_args()
        pos = 0
        chunk = 20000
        run_hits = {}
        while pos < total:
            end = min(total, pos + chunk)
            te = time.time()
            K.grid_epoch(sysid, X, len(hkl), *kargs,
                         stage.pmin.astype(np.float64), stage.steps.astype(np.float64),
                         counts, ordered, stage.vmin, stage.vmax,
                         max(1, prob.nmax - self._margin(sysid)), prob.nind, self._rmax(sysid), RP2MAX,
                         self.inp.rmin, mode, ncyc, npol, DELTAB, DELTAD,
                         states, pos, end, sol_p, sol_rp, sol_rp2, sol_ni,
                         sol_n, stats, stop)
            dt = time.time() - te
            pos = end
            best, _ = self._harvest(stage, rep, sol_p, sol_rp, sol_rp2, sol_ni,
                                    sol_n, run_hits, int(stats[:, 0].sum()))
            if best is not None:
                self._print_solution(best)
            self._progress('   grid %5.1f%%  best Rp %s' % (
                100 * pos / total,
                ('%.4f' % rep.best_rp) if rep.best_rp < 1 else '-'))
            if stop[0] == 2 or self.stop_requested:
                break
            if stop[0]:
                self.interesting = True
                rep.stopped = 'Rp < Rmin found (interesting result)'
                self._out('   YOU HAVE FOUND AN INTERESTING RESULT: Rp < Rmin !')
                break
            if self.store.full or not self._time_left():
                rep.stopped = 'stopped'
                break
            if dt < self.opts.epoch_seconds * 0.5:
                chunk *= 2
        rep.runs_done = 1
        rep.trials = int(stats[:, 0].sum())
        rep.refined = int(stats[:, 3].sum())


def _threads():
    if K.HAVE_NUMBA:
        import numba
        return numba.get_num_threads()
    return 1


def _fmt_big(x):
    x = float(x)
    if x >= 1e9:
        return '%.2fG' % (x / 1e9)
    if x >= 1e6:
        return '%.2fM' % (x / 1e6)
    if x >= 1e4:
        return '%.1fk' % (x / 1e3)
    return '%d' % round(x)


def _fmt_cell(sysid, c):
    if sysid == K.CUBIC:
        return 'a=%.4f' % c[0]
    if sysid in (K.HEXAGONAL, K.RHOMBOHEDRAL, K.TETRAGONAL):
        return 'a=%.4f c=%.4f' % (c[0], c[2])
    if sysid == K.ORTHORHOMBIC:
        return 'a=%.4f b=%.4f c=%.4f' % tuple(c[:3])
    if sysid == K.MONOCLINIC:
        return 'a=%.4f b=%.4f c=%.4f beta=%.3f' % (c[0], c[1], c[2], c[4])
    return 'a=%.4f b=%.4f c=%.4f al=%.2f be=%.2f ga=%.2f' % tuple(c)
