# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Post-processing of cell proposals.

* supercell reduction and Bravais lattice detection (SUPCEL / BRAV),
* final least-squares refinement of the cell and of a zero shift on the
  2theta values, with estimated standard deviations (replaces CELREF),
* figures of merit: de Wolff M(N), Smith-Snyder F(N), McMaille Rp and McM20,
* ranking of the cells.
"""
import math

import numpy as np

from . import crystal as C
from . import kernels as K

NARROW = 1.0 / 3.0          # tolerance factor of CALCUL2 (W/6 half width)
BRAV_FACTOR = {'P': 1.0, 'A': 2.0, 'B': 2.0, 'C': 2.0, 'I': 4.0, 'F': 6.0,
               'R': 6.0}
# order of the lattice point groups (holohedries)
HOLOHEDRY_ORDER = {K.CUBIC: 48, K.HEXAGONAL: 24, K.TETRAGONAL: 16,
                   K.RHOMBOHEDRAL: 12, K.ORTHORHOMBIC: 8, K.MONOCLINIC: 4,
                   K.TRICLINIC: 2}


# ---------------------------------------------------------------------------
#  Assignment helpers
# ---------------------------------------------------------------------------
def greedy_assign(tt_lines, tto, tol):
    """McMaille assignment: peaks in increasing order, each takes the
    closest still unused line within its tolerance (ties: last line)."""
    n = len(tto)
    assign = np.full(n, -1, dtype=np.int64)
    used = np.zeros(len(tt_lines), dtype=bool)
    lo = np.searchsorted(tt_lines, tto - tol, side='left')
    hi = np.searchsorted(tt_lines, tto + tol, side='right')
    for j in range(n):
        best, dbest = -1, tol[j]
        for k in range(lo[j], hi[j]):
            if used[k]:
                continue
            d = abs(tt_lines[k] - tto[j])
            if d <= dbest:
                best, dbest = k, d
        if best >= 0:
            used[best] = True
            assign[j] = best
    return assign


def candidates(tt_lines, groups, tto, tol, assign):
    """All indices of all lines within tolerance of each indexed peak
    (list of hkl arrays, equivalent indices included)."""
    lo = np.searchsorted(tt_lines, tto - tol, side='left')
    hi = np.searchsorted(tt_lines, tto + tol, side='right')
    out = []
    for j in range(len(tto)):
        if assign[j] < 0:
            continue
        out.append(np.concatenate([groups[k] for k in range(lo[j], hi[j])]))
    return out


def mcmaille_rp(tt_lines, tto, w2, iobs, fac=1.0):
    """Rp and Rp2 of McMaille for a list of calculated line positions."""
    tol = fac * w2
    a = greedy_assign(tt_lines, tto, tol)
    s = 0.0
    sind = 0.0
    for j, k in enumerate(a):
        if k >= 0:
            s += iobs[j] * (1.0 - abs(tt_lines[k] - tto[j]) / tol[j])
            sind += iobs[j]
    rp = 1.0 - s / iobs.sum()
    rp2 = 1.0 - s / sind if sind > 0 else 1.0
    return rp, rp2, int((a >= 0).sum()), a


# ---------------------------------------------------------------------------
#  Supercell reduction and Bravais lattice (SUPCEL / BRAV)
# ---------------------------------------------------------------------------
def _reduce_supercell(sysid, cell, cands):
    cell = cell.copy()
    if sysid == K.CUBIC:
        groups = [(0, 1, 2)]
    elif sysid in (K.HEXAGONAL, K.TETRAGONAL):
        groups = [(0, 1), (2,)]
    elif sysid == K.RHOMBOHEDRAL:
        groups = [(0, 1), (2,)]
    else:
        groups = [(0,), (1,), (2,)]
    changed = True
    guard = 0
    while changed and guard < 20:
        guard += 1
        changed = False
        for g in groups:
            gi = list(g)
            for n in ((5, 4, 2) if sysid == K.RHOMBOHEDRAL else (6, 5, 4, 3, 2)):
                ok, nonzero, newc = True, False, []
                for cs in cands:
                    m = np.all(cs[:, gi] % n == 0, axis=1)
                    if not m.any():
                        ok = False
                        break
                    sel = cs[m].copy()
                    if np.any(sel[:, gi] != 0):
                        nonzero = True
                    newc.append(sel)
                if ok and nonzero and sysid == K.RHOMBOHEDRAL:
                    trial = [cs.copy() for cs in newc]
                    for cs in trial:
                        cs[:, gi] //= n
                    obv = all(((-cs[:, 0] + cs[:, 1] + cs[:, 2]) % 3 == 0).any() for cs in trial)
                    rev = all(((cs[:, 0] - cs[:, 1] + cs[:, 2]) % 3 == 0).any() for cs in trial)
                    if not (obv or rev):
                        ok = False
                    elif not obv:          # reverse -> obverse setting
                        for cs in newc:
                            cs[:, 0] *= -1
                            cs[:, 1] *= -1
                if ok and nonzero:
                    for cs in newc:
                        cs[:, gi] //= n
                    cands = newc
                    for i in gi:
                        cell[i] /= n
                    changed = True
                    break
            if changed:
                break
        if not changed and sysid == K.TETRAGONAL:
            # C-centred tetragonal = primitive with a' = a/sqrt(2)
            ok, nonzero, newc = True, False, []
            for cs in cands:
                m = (cs[:, 0] + cs[:, 1]) % 2 == 0
                if not m.any():
                    ok = False
                    break
                sel = cs[m]
                if np.any(sel[:, :2] != 0):
                    nonzero = True
                t = sel.copy()
                t[:, 0] = (sel[:, 0] - sel[:, 1]) // 2
                t[:, 1] = (sel[:, 0] + sel[:, 1]) // 2
                newc.append(t)
            if ok and nonzero:
                cands = newc
                cell[0] /= math.sqrt(2.0)
                cell[1] /= math.sqrt(2.0)
                changed = True
    return cell, cands


def _detect_centring(sysid, cands, choices=None):
    if sysid == K.RHOMBOHEDRAL:
        return 'R'
    if not cands:
        return 'P'
    for c in (choices if choices is not None else C.SYSTEM_CENTRINGS[sysid]):
        if all(C.allowed_mask(cs, c).any() for cs in cands):
            return c
    return 'P'


def characterize(prob, sysid, params):
    """Supercell reduction + lattice centring of a refined proposal.

    Returns (sysid, cell, centring); a hexagonal cell whose indexed lines
    all obey the rhombohedral condition becomes rhombohedral (R)."""
    cell = C.params_to_cell(sysid, params)
    if sysid == K.MONOCLINIC and cell[4] < 90.0:
        cell[4] = 180.0 - cell[4]
    centring0 = 'R' if sysid == K.RHOMBOHEDRAL else 'P'
    q, hkl, groups = C.complete_lines(sysid, cell, prob.qcut * 1.02,
                                      centring0, members=True)
    tt = C.two_theta(q, prob.lam)
    tol = NARROW * prob.w2
    assign = greedy_assign(tt, prob.tto, tol)
    cands = candidates(tt, groups, prob.tto, tol, assign)
    if not cands:
        return sysid, cell, centring0
    cell, cands = _reduce_supercell(sysid, cell, cands)
    centring = _detect_centring(sysid, cands)
    if sysid == K.HEXAGONAL and len(cands) >= 3:
        nonzero = any(np.any(cs[:, :2] != 0) for cs in cands)
        obv = all(((-cs[:, 0] + cs[:, 1] + cs[:, 2]) % 3 == 0).any() for cs in cands)
        rev = all(((cs[:, 0] - cs[:, 1] + cs[:, 2]) % 3 == 0).any() for cs in cands)
        if nonzero and (obv or rev):
            # reverse setting -> obverse by a 180 deg rotation about c
            return K.RHOMBOHEDRAL, cell, 'R'
    if sysid == K.MONOCLINIC and centring in ('B', 'F'):
        # B (h+l even) is a primitive cell of half volume; F becomes C
        B = C.direct_basis(cell)
        nb = np.array([B[0], B[1], 0.5 * (B[0] + B[2])])
        cell = C.basis_to_cell(nb)
        newc = []
        for cs in cands:
            m = (cs[:, 0] + cs[:, 2]) % 2 == 0
            t = cs[m].copy()
            t[:, 2] = (cs[m][:, 0] + cs[m][:, 2]) // 2
            newc.append(t)
        cands = newc
        if cell[4] < 90.0:
            cell[4] = 180.0 - cell[4]
        centring = _detect_centring(sysid, cands, ['I', 'A', 'C'])
    if sysid == K.TRICLINIC:
        cell = C.reduced_cell(cell, centring)
        centring = 'P'
    if sysid == K.MONOCLINIC and centring == 'P':
        cell = C.reduce_monoclinic(cell)
    if sysid == K.MONOCLINIC and centring in ('I', 'A', 'C'):
        cell, centring = C.standard_monoclinic_c(cell, centring)
    if sysid == K.ORTHORHOMBIC and centring in ('A', 'B'):
        # conventional C setting by a cyclic permutation of the axes
        if centring == 'A':
            cell = np.array([cell[1], cell[2], cell[0], 90.0, 90.0, 90.0])
        else:
            cell = np.array([cell[2], cell[0], cell[1], 90.0, 90.0, 90.0])
        centring = 'C'
    return sysid, cell, centring


# ---------------------------------------------------------------------------
#  Final least squares refinement on 2theta (cell + zero shift)
# ---------------------------------------------------------------------------
def _dtt_dq(q, lam):
    x = 0.5 * lam * np.sqrt(q)
    return (360.0 / math.pi) * (lam / (4.0 * np.sqrt(q))) / np.sqrt(1.0 - x * x)


# two-sided 95 % quantiles of Student's t distribution
_T975 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365,
         8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179, 13: 2.160, 14: 2.145,
         15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093, 20: 2.086, 21: 2.080,
         22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060, 26: 2.056, 27: 2.052, 28: 2.048,
         29: 2.045, 30: 2.042, 40: 2.021, 60: 2.000, 120: 1.980}


def t95(dof):
    """Two-sided 95 % Student t factor for `dof` degrees of freedom."""
    if dof < 1:
        return float('nan')
    if dof in _T975:
        return _T975[dof]
    keys = sorted(_T975)
    if dof > keys[-1]:
        lo, hi, tl, th = 120, float('inf'), 1.980, 1.960
    else:
        lo = max(k for k in keys if k < dof)
        hi = min(k for k in keys if k > dof)
        tl, th = _T975[lo], _T975[hi]
    # linear interpolation in 1/dof
    x, xl = 1.0 / dof, 1.0 / lo
    xh = 0.0 if hi == float('inf') else 1.0 / hi
    return th + (tl - th) * (x - xh) / (xl - xh)


def _residuals_jacobian(gc, z, Xa, tto, lam, refine_zero):
    qc = Xa @ gc
    if np.any(qc <= 0) or np.any(0.5 * lam * np.sqrt(qc) >= 1):
        return None, None
    r = (tto + z) - C.two_theta(qc, lam)
    J = -_dtt_dq(qc, lam)[:, None] * Xa
    if refine_zero:
        J = np.hstack([J, np.ones((len(r), 1))])
    return r, J


def _gauss_newton(sysid, gc, z, Xa, tto, lam, refine_zero, ncyc=8, sw=None):
    """Weighted Gauss-Newton on 2theta: minimises sum w_i r_i^2 with
    r_i = (2th_obs,i + z) - 2th_calc,i and w_i = sw_i^2."""
    npm = len(gc)
    if sw is None:
        sw = np.ones(len(tto))
    for _ in range(ncyc):
        r, J = _residuals_jacobian(gc, z, Xa, tto, lam, refine_zero)
        if r is None:
            return None, None, None
        delta, *_ = np.linalg.lstsq(sw[:, None] * J, -sw * r, rcond=None)
        gc = gc + delta[:npm]
        if refine_zero:
            z = z + delta[npm]
        if np.max(np.abs(delta[:npm] / np.maximum(np.abs(gc), 1e-12))) < 1e-10:
            break
    r, J = _residuals_jacobian(gc, z, Xa, tto, lam, refine_zero)
    if r is None:
        return None, None, None
    return gc, z, (r, J)


# derived quantities whose uncertainties are reported
DERIVED = ('a', 'b', 'c', 'alpha', 'beta', 'gamma', 'V', 'zero')


def _derived(sysid, gc, z):
    cell = C.gc_to_cell(sysid, gc)
    if cell is None:
        return None
    return np.r_[cell, C.volume(cell), z]


def _derived_jacobian(sysid, gc, z, use_zero):
    """d(a, b, c, alpha, beta, gamma, V, zero) / d(parameters), numerically
    (central differences); parameters = reciprocal metric terms [+ zero]."""
    npm = len(gc)
    G = np.zeros((len(DERIVED), npm + (1 if use_zero else 0)))
    for i in range(npm):
        h = 1e-6 * max(abs(gc[i]), 1e-8)
        gp, gm = gc.copy(), gc.copy()
        gp[i] += h
        gm[i] -= h
        dp, dm = _derived(sysid, gp, z), _derived(sysid, gm, z)
        if dp is None or dm is None:
            return None
        G[:, i] = (dp - dm) / (2 * h)
    if use_zero:
        G[7, npm] = 1.0
    return G


def refine_final(prob, sysid, cell, centring, refine_zero=True, schedule=None):
    """Least squares refinement of the cell (and zero shift) on 2theta, with
    the uncertainties of all the derived quantities.

    The zero shift z is defined like the McMaille/TREOR zero point: it is
    *added* to the observed 2theta values.  The method is documented in
    README.md, section "Uncertainties".
    """
    lam = prob.lam
    npm = K.nparams(sysid)
    z = 0.0
    cell = cell.copy()
    result = None
    last_assign = None
    # coarse-to-fine assignment windows: near-identical starting cells then
    # converge to the same least-squares minimum
    if schedule is None:
        schedule = [1.0, 0.5, NARROW, NARROW, NARROW, NARROW]
    for outer, fac in enumerate(schedule):
        q, hkl = C.complete_lines(sysid, cell, prob.qcut * 1.05, centring)
        tt = C.two_theta(q, lam)
        assign = greedy_assign(tt, prob.tto + z, fac * prob.w2)
        J = np.where(assign >= 0)[0]
        nfree = npm + (1 if refine_zero else 0)
        if len(J) < nfree + 1:
            break
        Xa = C.design_matrix(sysid, hkl[assign[J]])
        # relative weights from the individual widths (all 1 when W > 0)
        wid = prob.width[J]
        sw = np.mean(wid) / wid
        gc0 = C.cell_to_gc(sysid, cell)
        use_zero = refine_zero and len(J) >= nfree + 2
        gc, z1, extra = _gauss_newton(sysid, gc0, z, Xa, prob.tto[J], lam, use_zero, sw=sw)
        if gc is None or (use_zero and abs(z1) > 1.0):
            gc, z1, extra = _gauss_newton(sysid, gc0, 0.0, Xa, prob.tto[J], lam, False, sw=sw)
            use_zero = False
            if gc is None:
                break
        newcell = C.gc_to_cell(sysid, gc)
        if newcell is None:
            break
        cell, z = newcell, z1
        result = (gc, z, extra, J, use_zero, Xa, sw, hkl[assign[J]])
        if fac == NARROW and last_assign is not None and \
                np.array_equal(assign, last_assign):
            break
        last_assign = assign
    out = dict(cell=cell, zero=z, zero_refined=False, esd=np.zeros(6),
               zero_esd=0.0, sigma=float('nan'), volume_esd=float('nan'),
               nref=0, nparam=0, dof=0, t95=float('nan'), cov=None,
               jack_esd=None, influence=None, dzero=None)
    if result is None:
        return out
    gc, z, (r, Jm), Jidx, use_zero, Xa, sw, hkl_used = result
    n, p = Jm.shape
    dof = n - p
    rw = sw * r
    Jw = sw[:, None] * Jm
    # scale of the errors from the residuals: s^2 = sum w r^2 / (n - p)
    s2 = float(rw @ rw / dof) if dof > 0 else float('nan')
    try:
        cov_p = s2 * np.linalg.inv(Jw.T @ Jw)
    except np.linalg.LinAlgError:
        cov_p = np.full((p, p), np.nan)
    G = _derived_jacobian(sysid, gc, z, use_zero)
    if G is None:
        cov = np.full((len(DERIVED), len(DERIVED)), np.nan)
    else:
        cov = G @ cov_p @ G.T
    sig = np.sqrt(np.maximum(np.diag(cov), 0.0))
    # zero not refined: sensitivity of the results to an error of the fixed
    # zero point (d derived / d zero, per degree), from the normal equations
    dzero = None
    if not use_zero and G is not None:
        try:
            dp = -np.linalg.solve(Jw.T @ Jw, Jw.T @ sw)
            dzero = G @ dp
        except np.linalg.LinAlgError:
            dzero = None
    # jackknife: refit leaving out each peak in turn (same assignment)
    jack, infl = None, None
    if dof >= 2 and np.isfinite(s2):
        vals = []
        for k in range(n):
            m = np.arange(n) != k
            gk, zk, ex = _gauss_newton(sysid, gc.copy(), z, Xa[m], prob.tto[Jidx][m], lam,
                                       use_zero, ncyc=6, sw=sw[m])
            dk = _derived(sysid, gk, zk) if gk is not None else None
            if dk is None:
                vals = None
                break
            vals.append(dk)
        if vals is not None:
            V = np.array(vals)
            full = _derived(sysid, gc, z)
            jack = np.sqrt((n - 1) / n * np.sum((V - V.mean(axis=0)) ** 2, axis=0))
            # influence of each peak on the volume
            dv = V[:, 6] - full[6]
            k = int(np.argmax(np.abs(dv)))
            infl = dict(peak=int(Jidx[k]) + 1, hkl=tuple(int(x) for x in hkl_used[k]),
                        dV=float(dv[k]), nsig=float(abs(dv[k]) / sig[6]) if sig[6] > 0 else 0.0)
    out.update(cell=cell, zero=z, zero_refined=use_zero, esd=sig[:6].copy(),
               zero_esd=float(sig[7]) if use_zero else 0.0,
               sigma=math.sqrt(s2) if s2 == s2 else float('nan'),
               volume_esd=float(sig[6]), nref=n, nparam=p, dof=dof, t95=t95(dof),
               cov=cov, jack_esd=jack, influence=infl, weighted=bool(np.ptp(sw) > 0),
               dzero=dzero)
    return out


# ---------------------------------------------------------------------------
#  Figures of merit and peak table
# ---------------------------------------------------------------------------
def _fit_rp(prob, sysid, centring, ref):
    """McMaille Rp (full column width) of a refined cell, zero shift applied."""
    try:
        q, _ = C.complete_lines(sysid, ref['cell'], prob.qcut * 1.05, centring)
    except Exception:
        return 1.0
    tt = C.two_theta(q, prob.lam)
    tt = np.sort(tt[np.isfinite(tt)]) - ref['zero']
    if not len(tt):
        return 1.0
    return mcmaille_rp(tt, prob.tto, prob.w2, prob.iobs, 1.0)[0]


def refine_best(prob, sysid, cell, centring, refine_zero=True):
    """Final refinement started twice: with the assignment window narrowing
    from W/2 (default) and with the narrow window W/6 from the start.  With
    a wide W and a dense pattern the first can lock onto wrong reflections;
    the result with the lower Rp is kept."""
    ref = refine_final(prob, sysid, cell, centring, refine_zero)
    alt = refine_final(prob, sysid, cell, centring, refine_zero, schedule=[NARROW] * 6)
    if alt['nref'] and _fit_rp(prob, sysid, centring, alt) < _fit_rp(prob, sysid, centring, ref) - 1e-9:
        return alt
    return ref


def analyse(prob, sol, refine_zero=True):
    sysid, centring = sol.sysid, sol.centring
    lam = prob.lam
    ref = refine_best(prob, sysid, sol.cell, centring, refine_zero)
    cell, z = ref['cell'], ref['zero']
    tto_c = prob.tto + z
    q, hkl = C.complete_lines(sysid, cell, prob.qcut * 1.05, centring)
    tt = C.two_theta(q, lam)
    tol = NARROW * prob.w2
    assign = greedy_assign(tt, tto_c, tol)
    idx = np.where(assign >= 0)[0]
    nidx = len(idx)
    # McMaille Rp with the full column width, on the refined cell
    rp_w, rp2_w, nind_w, _ = mcmaille_rp(tt, tto_c, prob.w2, prob.iobs, 1.0)
    # de Wolff M(N) and Smith & Snyder F(N) on the first N indexed lines
    N = min(20, nidx)
    m20 = f20 = float('nan')
    ncalc = ncalc_p = 0
    if N >= 2:
        jj = idx[:N]
        qo = C.q_from_two_theta(tto_c[jj], lam)
        qc = q[assign[jj]]
        eps_q = float(np.mean(np.abs(qo - qc)))
        eps_t = float(np.mean(np.abs(tto_c[jj] - tt[assign[jj]])))
        qn = qo[-1]
        ncalc = C.count_distinct(q[q <= qn * (1 + 1e-6)])
        if centring not in ('P', 'R'):
            qp, _ = C.complete_lines(sysid, cell, qn * 1.000001, 'P')
            ncalc_p = C.count_distinct(qp)
        else:
            ncalc_p = ncalc
        m20 = qn / (2.0 * max(eps_q, 1e-12) * max(ncalc, 1))
        f20 = N / (max(eps_t, 1e-9) * max(ncalc, 1))
    rp_search = max(sol.rp, 0.001)
    rp_fin = max(rp_w, 0.001)
    sym = C.SYSTEMS[sysid]['sym_factor']
    brav = BRAV_FACTOR.get(centring, 1.0)
    # McM20 as in McMaille 4.00: Rp of the Monte Carlo refinement (the
    # quantity optimised by the search), lines of the primitive lattice
    # the search Rp (optimised directly by the Monte Carlo) is used when it
    # is consistent with the refined cell, otherwise the refined value
    rp_best = min(rp_search, rp_fin) if rp_fin <= 2.0 * rp_search + 0.02 else rp_fin
    mcm20 = 100.0 / (rp_best * max(ncalc_p, 1)) * brav * sym
    # ranking score: same Rp based figure, but N20 counts the distinct lines
    # of the actual lattice (centring absences included) instead of using
    # the crude Bravais factor, which over-rewards R/F/I supercells.
    score = 100.0 / (rp_best * max(ncalc, 1)) * sym
    # peak table
    rows = []
    for j in range(prob.n):
        k = assign[j]
        row = dict(i=j + 1, tt_obs=prob.tto[j], tt_corr=tto_c[j],
                   d_obs=lam / (2 * math.sin(math.radians(tto_c[j] / 2))),
                   intensity=prob.iobs[j], indexed=k >= 0)
        if k < 0:
            kk = int(np.argmin(np.abs(tt - tto_c[j]))) if len(tt) else -1
        else:
            kk = k
        if kk >= 0:
            row.update(hkl=tuple(int(x) for x in hkl[kk]), tt_calc=tt[kk],
                       d_calc=1.0 / math.sqrt(q[kk]), delta=tto_c[j] - tt[kk])
            lo = np.searchsorted(tt, tto_c[j] - tol[j], 'left')
            hi = np.searchsorted(tt, tto_c[j] + tol[j], 'right')
            row['alternatives'] = [tuple(int(x) for x in hkl[m])
                                   for m in range(lo, hi) if m != kk]
        rows.append(row)
    sg_name, sg_num, symops = C.space_group(sysid, centring)
    return dict(cell=cell, esd=ref['esd'], volume=C.volume(cell),
                volume_esd=ref.get('volume_esd', 0.0), zero=z,
                zero_esd=ref['zero_esd'], zero_refined=ref['zero_refined'],
                sigma_tt=ref['sigma'], n_indexed=nidx, n_peaks=prob.n,
                n_indexed_wide=nind_w, rp=rp_fin, rp2=rp2_w,
                rp_search=rp_search, m20=m20, f20=f20, n_fom=N,
                ncalc=ncalc, ncalc_p=ncalc_p, mcm20=mcm20, score=score,
                rp_best=rp_best,
                eps_tt=(np.mean(np.abs([r['delta'] for r in rows if r['indexed']]))
                        if nidx else float('nan')),
                rows=rows, lines_q=q, lines_hkl=hkl, sg_name=sg_name,
                sg_number=sg_num, symops=symops,
                nref=ref['nref'], nparam=ref['nparam'], dof=ref['dof'],
                t95=ref['t95'], cov=ref['cov'], jack_esd=ref['jack_esd'],
                influence=ref['influence'], weighted=ref.get('weighted', False),
                dzero=ref.get('dzero'))


def rank_key(sol):
    """Ranking: score = 100/(Rp*N20) x symmetry factor (McM20 with the
    lattice absences counted exactly), then M(N)."""
    a = sol.analysis
    return (-a['score'], -(a['m20'] if a['m20'] == a['m20'] else 0.0))


PATTERN_RTOL = 2e-3      # relative tolerance on Q (0.1 % on d)


def _pattern(prob, sol):
    """Calculated line positions (Q) up to the last observed peak, lines
    closer than PATTERN_RTOL merged."""
    q = sol.analysis['lines_q']
    q = np.sort(q[q <= prob.qcut])
    if len(q) == 0:
        return q
    keep = np.concatenate([[True], np.diff(q) > PATTERN_RTOL * q[1:]])
    return q[keep]


def same_pattern(p1, p2, rtol=PATTERN_RTOL):
    """Two cells predicting the same set of line positions are equivalent
    explanations of the peak list (e.g. cubic P and tetragonal P with
    a/sqrt(2), or hexagonal P and orthorhombic (a/2, a*sqrt(3)/2, c))."""
    if len(p1) != len(p2) or len(p1) == 0:
        return False
    return float(np.max(np.abs(p1 - p2) / p2)) <= rtol


def analyse_all(prob, store, refine_zero=True, per_system=40, overall=120):
    """Final refinement and figures of merit, then ranking.

    The proposals to analyse are pre-selected by search Rp *per crystal
    system* (low symmetry cells always reach lower Rp values on noisy data,
    so a global Rp cut would hide the high symmetry solutions)."""
    sols = sorted(store.solutions, key=lambda s: s.rp)
    chosen, seen = [], set()
    by_sys = {}
    for s in sols:
        by_sys.setdefault(s.sysid, []).append(s)
    for lst in by_sys.values():
        for s in lst[:per_system]:
            chosen.append(s)
            seen.add(id(s))
    for s in sols[:overall]:
        if id(s) not in seen:
            chosen.append(s)
            seen.add(id(s))
    for s in chosen:
        store.characterize(s)
        s.analysis = analyse(prob, s, refine_zero)
    done = sorted(chosen, key=rank_key)
    # the final refinement can make different proposals converge: merge
    merged = []
    for s in done:
        a = s.analysis
        key = C.lattice_key(a['cell'], s.centring)
        for m in merged:
            if m.sysid == s.sysid and C.same_key(key, m.analysis['key']):
                m.nsol += s.nsol
                break
        else:
            a['key'] = key
            merged.append(s)
    # Equivalent descriptions: the same lattice in several crystal systems
    # (a cubic F lattice is also rhombohedral with alpha = 60 deg) or
    # different lattices giving exactly the same line positions.  Each group
    # is ranked by its best score and presented by its highest-symmetry
    # (then smallest-volume) member among those that fit as well.
    pats = {id(s): _pattern(prob, s) for s in merged}
    groups = []
    for s in merged:
        for g in groups:
            r = g[0]
            if (C.same_key(s.analysis['key'], r.analysis['key'], 2e-3, 3e-3)
                    or same_pattern(pats[id(s)], pats[id(r)])):
                g.append(s)
                break
        else:
            groups.append([s])
    ranked_groups = []
    for g in groups:
        # members that fit "as well": as many indexed peaks (one less
        # tolerated) and a score (which includes the symmetry factor) not
        # far below the best of the group
        nmax = max(s.analysis['n_indexed'] for s in g)
        smax = max(s.analysis['score'] for s in g)
        ok = [s for s in g if s.analysis['n_indexed'] >= nmax - 1
              and s.analysis['score'] >= 0.25 * smax]
        rep = max(ok, key=lambda s: (HOLOHEDRY_ORDER[s.sysid],
                                     -round(s.analysis['volume'], 1),
                                     s.analysis['score']))
        others = sorted([s for s in g if s is not rep], key=rank_key)
        score = max(s.analysis['score'] for s in g)
        ranked_groups.append((score, [rep] + others))
    ranked_groups.sort(key=lambda t: -t[0])
    out = []
    for _, g in ranked_groups:
        first = len(out) + 1
        for i, s in enumerate(g):
            s.analysis['same_as'] = None if i == 0 else first
            s.analysis['supercell_of'] = None
            out.append(s)
    # flag supercells: all lines of a better ranked, smaller cell are among
    # the lines of this one, and the volume ratio is an integer
    reps = [(i, s) for i, s in enumerate(out) if s.analysis['same_as'] is None]
    for i, s in reps:
        pb = pats[id(s)]
        for j, t in reps:
            if j >= i:
                break
            ratio = s.analysis['volume'] / t.analysis['volume']
            n = round(ratio)
            if n < 2 or abs(ratio - n) > 0.02 * n:
                continue
            pa = pats[id(t)]
            if len(pa) == 0 or len(pb) < len(pa):
                continue
            k = np.searchsorted(pb, pa)
            k0 = np.clip(k - 1, 0, len(pb) - 1)
            k1 = np.clip(k, 0, len(pb) - 1)
            d = np.minimum(np.abs(pb[k0] - pa), np.abs(pb[k1] - pa)) / pa
            if np.all(d <= PATTERN_RTOL):
                s.analysis['supercell_of'] = (j + 1, n)
                break
    return out


def select_distinct(ranked, n):
    """The n best cells describing different lattices."""
    return [s for s in ranked if s.analysis.get('same_as') is None][:n]
