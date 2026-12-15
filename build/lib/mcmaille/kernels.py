# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version.  This program is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
# Public License for more details.  You should have received a copy of the
# GNU General Public License along with this program.  If not, see
# <https://www.gnu.org/licenses/>.
"""Compiled computational kernels (numba).

Everything that runs millions of times lives here.  The functions are
written in plain Python with explicit loops so that numba can compile them
to machine code; without numba they still run (very slowly) as ordinary
Python, which is only useful for small tests.

Main ideas compared with the FORTRAN original
---------------------------------------------
* Work in Q = 1/d^2 space.  Q of a reflection is linear in a compact
  reciprocal metric vector ``gc`` (1 to 6 numbers depending on the crystal
  system), so Q = X[k] . gc with a pre-computed design matrix X.  No
  trigonometry is needed for the (hundreds of) calculated reflections, only
  for the few that fall inside an observed peak window.
* Observed windows are found through a lookup table over Q, so testing a
  calculated reflection costs O(1) instead of a loop over all peaks.
* Cell "refinement" of a promising Monte Carlo proposal is done by
  iterated linear least squares on the metric (assign -> solve -> re-assign),
  followed by a short stochastic polish, instead of thousands of random
  trial perturbations.  The original pure Monte Carlo refinement is kept as
  an option (``refine_mode = 0``).
* Many independent Markov chains run in parallel threads (prange).
"""
import math

import numpy as np

try:  # pragma: no cover - import guard
    from numba import njit, prange
    HAVE_NUMBA = True
except ImportError:  # pragma: no cover
    HAVE_NUMBA = False

    def njit(*args, **kwargs):
        if len(args) == 1 and callable(args[0]) and not kwargs:
            return args[0]

        def deco(func):
            return func
        return deco

    prange = range

DEG = math.pi / 180.0

# Crystal system identifiers (same numbering as IFILE in the FORTRAN code)
CUBIC, HEXAGONAL, TETRAGONAL, ORTHORHOMBIC, MONOCLINIC, TRICLINIC, \
    RHOMBOHEDRAL = 1, 2, 3, 4, 5, 6, 7

MAXCAND = 24          # max calculated reflections kept per observed window


# --------------------------------------------------------------------------
#  Random numbers: xorshift64* (one independent state per chain)
# --------------------------------------------------------------------------
@njit(cache=True)
def rand01(state, i):
    x = state[i]
    x ^= x >> np.uint64(12)
    x ^= x << np.uint64(25)
    x ^= x >> np.uint64(27)
    state[i] = x
    y = (x * np.uint64(2685821657736338717)) >> np.uint64(11)
    return float(y) * (1.0 / 9007199254740992.0)


# --------------------------------------------------------------------------
#  Cell / metric conversions
# --------------------------------------------------------------------------
@njit(cache=True)
def nparams(sysid):
    if sysid == CUBIC:
        return 1
    if sysid == HEXAGONAL or sysid == TETRAGONAL or sysid == RHOMBOHEDRAL:
        return 2
    if sysid == ORTHORHOMBIC:
        return 3
    if sysid == MONOCLINIC:
        return 4
    return 6


@njit(cache=True)
def is_angle(sysid, i):
    if sysid == MONOCLINIC:
        return i == 3
    if sysid == TRICLINIC:
        return i >= 3
    return False


@njit(cache=True)
def length_power(sysid, i):
    """Exponent k of V ~ p_i**k for length parameters (0 for angles)."""
    if sysid == CUBIC:
        return 3
    if sysid == HEXAGONAL or sysid == TETRAGONAL or sysid == RHOMBOHEDRAL:
        return 2 if i == 0 else 1
    if is_angle(sysid, i):
        return 0
    return 1


@njit(cache=True)
def params_to_cell(sysid, p, cell):
    if sysid == CUBIC:
        cell[0] = p[0]; cell[1] = p[0]; cell[2] = p[0]
        cell[3] = 90.0; cell[4] = 90.0; cell[5] = 90.0
    elif sysid == HEXAGONAL or sysid == RHOMBOHEDRAL:
        cell[0] = p[0]; cell[1] = p[0]; cell[2] = p[1]
        cell[3] = 90.0; cell[4] = 90.0; cell[5] = 120.0
    elif sysid == TETRAGONAL:
        cell[0] = p[0]; cell[1] = p[0]; cell[2] = p[1]
        cell[3] = 90.0; cell[4] = 90.0; cell[5] = 90.0
    elif sysid == ORTHORHOMBIC:
        cell[0] = p[0]; cell[1] = p[1]; cell[2] = p[2]
        cell[3] = 90.0; cell[4] = 90.0; cell[5] = 90.0
    elif sysid == MONOCLINIC:
        cell[0] = p[0]; cell[1] = p[1]; cell[2] = p[2]
        cell[3] = 90.0; cell[4] = p[3]; cell[5] = 90.0
    else:
        for i in range(6):
            cell[i] = p[i]


@njit(cache=True)
def cell_to_params(sysid, cell, p):
    if sysid == CUBIC:
        p[0] = cell[0]
    elif sysid == HEXAGONAL or sysid == RHOMBOHEDRAL or sysid == TETRAGONAL:
        p[0] = cell[0]; p[1] = cell[2]
    elif sysid == ORTHORHOMBIC:
        p[0] = cell[0]; p[1] = cell[1]; p[2] = cell[2]
    elif sysid == MONOCLINIC:
        p[0] = cell[0]; p[1] = cell[1]; p[2] = cell[2]; p[3] = cell[4]
    else:
        for i in range(6):
            p[i] = cell[i]


@njit(cache=True)
def cell_volume(cell):
    ca = math.cos(cell[3] * DEG)
    cb = math.cos(cell[4] * DEG)
    cg = math.cos(cell[5] * DEG)
    t = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg
    if t <= 1e-12:
        return -1.0
    return cell[0] * cell[1] * cell[2] * math.sqrt(t)


@njit(cache=True)
def cell_to_g6(cell, g6):
    """Reciprocal metric A,B,C,D,E,F with Q = Ah2+Bk2+Cl2+Dkl+Ehl+Fhk."""
    a = cell[0]; b = cell[1]; c = cell[2]
    if a <= 0.0 or b <= 0.0 or c <= 0.0:
        return False
    ca = math.cos(cell[3] * DEG); cb = math.cos(cell[4] * DEG)
    cg = math.cos(cell[5] * DEG)
    sa = math.sin(cell[3] * DEG); sb = math.sin(cell[4] * DEG)
    sg = math.sin(cell[5] * DEG)
    t = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg
    if t <= 1e-12 or sa <= 0.0 or sb <= 0.0 or sg <= 0.0:
        return False
    v = a * b * c * math.sqrt(t)
    ast = b * c * sa / v
    bst = a * c * sb / v
    cst = a * b * sg / v
    cas = (cb * cg - ca) / (sb * sg)
    cbs = (ca * cg - cb) / (sa * sg)
    cgs = (ca * cb - cg) / (sa * sb)
    g6[0] = ast * ast
    g6[1] = bst * bst
    g6[2] = cst * cst
    g6[3] = 2.0 * bst * cst * cas
    g6[4] = 2.0 * ast * cst * cbs
    g6[5] = 2.0 * ast * bst * cgs
    return True


@njit(cache=True)
def g6_to_cell(g6, cell):
    m11 = g6[0]; m22 = g6[1]; m33 = g6[2]
    m23 = 0.5 * g6[3]; m13 = 0.5 * g6[4]; m12 = 0.5 * g6[5]
    if m11 <= 0.0 or m22 <= 0.0 or m33 <= 0.0:
        return False
    if m11 * m22 - m12 * m12 <= 0.0:
        return False
    det = (m11 * (m22 * m33 - m23 * m23) - m12 * (m12 * m33 - m23 * m13)
           + m13 * (m12 * m23 - m22 * m13))
    if det <= 0.0:
        return False
    i11 = (m22 * m33 - m23 * m23) / det
    i22 = (m11 * m33 - m13 * m13) / det
    i33 = (m11 * m22 - m12 * m12) / det
    i12 = (m13 * m23 - m12 * m33) / det
    i13 = (m12 * m23 - m13 * m22) / det
    i23 = (m12 * m13 - m11 * m23) / det
    a = math.sqrt(i11); b = math.sqrt(i22); c = math.sqrt(i33)
    x = i23 / (b * c); y = i13 / (a * c); z = i12 / (a * b)
    if x > 1.0 or x < -1.0 or y > 1.0 or y < -1.0 or z > 1.0 or z < -1.0:
        return False
    cell[0] = a; cell[1] = b; cell[2] = c
    cell[3] = math.acos(x) / DEG
    cell[4] = math.acos(y) / DEG
    cell[5] = math.acos(z) / DEG
    return True


@njit(cache=True)
def g6_to_gc(sysid, g6, gc):
    if sysid == CUBIC:
        gc[0] = g6[0]
    elif sysid == HEXAGONAL or sysid == RHOMBOHEDRAL or sysid == TETRAGONAL:
        gc[0] = g6[0]; gc[1] = g6[2]
    elif sysid == ORTHORHOMBIC:
        gc[0] = g6[0]; gc[1] = g6[1]; gc[2] = g6[2]
    elif sysid == MONOCLINIC:
        gc[0] = g6[0]; gc[1] = g6[1]; gc[2] = g6[2]; gc[3] = g6[4]
    else:
        for i in range(6):
            gc[i] = g6[i]


@njit(cache=True)
def gc_to_g6(sysid, gc, g6):
    for i in range(6):
        g6[i] = 0.0
    if sysid == CUBIC:
        g6[0] = gc[0]; g6[1] = gc[0]; g6[2] = gc[0]
    elif sysid == HEXAGONAL or sysid == RHOMBOHEDRAL:
        g6[0] = gc[0]; g6[1] = gc[0]; g6[2] = gc[1]; g6[5] = gc[0]
    elif sysid == TETRAGONAL:
        g6[0] = gc[0]; g6[1] = gc[0]; g6[2] = gc[1]
    elif sysid == ORTHORHOMBIC:
        g6[0] = gc[0]; g6[1] = gc[1]; g6[2] = gc[2]
    elif sysid == MONOCLINIC:
        g6[0] = gc[0]; g6[1] = gc[1]; g6[2] = gc[2]; g6[4] = gc[3]
    else:
        for i in range(6):
            g6[i] = gc[i]


@njit(cache=True)
def params_to_gc(sysid, p, gc, cell, g6):
    params_to_cell(sysid, p, cell)
    if not cell_to_g6(cell, g6):
        return False
    g6_to_gc(sysid, g6, gc)
    return True


@njit(cache=True)
def gc_to_params(sysid, gc, p, cell, g6):
    gc_to_g6(sysid, gc, g6)
    if not g6_to_cell(g6, cell):
        return False
    cell_to_params(sysid, cell, p)
    return True


# --------------------------------------------------------------------------
#  The cost function (CALCUL1 / CALCUL2 of the FORTRAN code)
# --------------------------------------------------------------------------
@njit(cache=True)
def evaluate(gc, npm, X, nh, qcut, maxkeep, tab_lo, tab_hi, tab_scale,
             qlo, qhi, tto, w2, iobs, sumi, lam, fac,
             cand_k, cand_q, cand_n, used, stamp, assign):
    """Columnar-profile comparison of a trial cell with the peak list.

    Returns (status, Rp, Rp2, n_indexed); status 0 = ok, 1 = too many
    calculated reflections below the cut-off (cell rejected).

    Rp  = 1 - sum(I*overlap)/sum(I)            (all peaks)
    Rp2 = 1 - sum(I*overlap)/sum(I indexed)    (indexed peaks only)
    The overlap of a peak is 1 - |2theta_calc - 2theta_obs| / (fac*W/2) for
    the closest still unused calculated reflection, peaks being processed in
    increasing 2theta order (greedy, as in McMaille).
    """
    n = tto.shape[0]
    maxc = cand_k.shape[1]
    ntab = tab_lo.shape[0]
    for j in range(n):
        cand_n[j] = 0
    keep = 0
    for k in range(nh):
        q = 0.0
        for m in range(npm):
            q += X[k, m] * gc[m]
        if q > qcut or q <= 0.0:
            continue
        keep += 1
        if keep > maxkeep:
            return 1, 1.0, 1.0, 0
        b = int(q * tab_scale)
        if b >= ntab:
            b = ntab - 1
        for j in range(tab_lo[b], tab_hi[b]):
            if q >= qlo[j] and q <= qhi[j]:
                c = cand_n[j]
                if c < maxc:
                    cand_k[j, c] = k
                    cand_q[j, c] = q
                    cand_n[j] = c + 1
    hl = 0.5 * lam
    s = 0.0
    sind = 0.0
    nind = 0
    for j in range(n):
        assign[j] = -1
        demax = fac * w2[j]
        best = -1
        for c in range(cand_n[j]):
            k = cand_k[j, c]
            if used[k] == stamp:
                continue
            x = hl * math.sqrt(cand_q[j, c])
            if x >= 1.0:
                continue
            de = abs(2.0 * math.asin(x) / DEG - tto[j])
            if de <= demax:
                demax = de
                best = k
        if best >= 0:
            used[best] = stamp
            assign[j] = best
            nind += 1
            s += iobs[j] * (1.0 - demax / (fac * w2[j]))
            sind += iobs[j]
    rp = 1.0 - s / sumi
    rp2 = 1.0
    if sind > 0.0:
        rp2 = 1.0 - s / sind
    return 0, rp, rp2, nind


# --------------------------------------------------------------------------
#  Small dense linear solver (Gaussian elimination, partial pivoting)
# --------------------------------------------------------------------------
@njit(cache=True)
def solve_small(a, b, x, n):
    for i in range(n):
        piv = i
        vmax = abs(a[i, i])
        for r in range(i + 1, n):
            if abs(a[r, i]) > vmax:
                vmax = abs(a[r, i])
                piv = r
        if vmax <= 1e-300:
            return False
        if piv != i:
            for cidx in range(n):
                t = a[i, cidx]; a[i, cidx] = a[piv, cidx]; a[piv, cidx] = t
            t = b[i]; b[i] = b[piv]; b[piv] = t
        for r in range(i + 1, n):
            f = a[r, i] / a[i, i]
            if f != 0.0:
                for cidx in range(i, n):
                    a[r, cidx] -= f * a[i, cidx]
                b[r] -= f * b[i]
    for i in range(n - 1, -1, -1):
        s = b[i]
        for cidx in range(i + 1, n):
            s -= a[i, cidx] * x[cidx]
        if abs(a[i, i]) <= 1e-300:
            return False
        x[i] = s / a[i, i]
    return True


@njit(cache=True)
def lsq_metric(npm, X, assign, qobs, wobs, gc_out, nmat, rvec):
    """Weighted linear least squares of the compact metric on assigned peaks.

    Minimises sum_j w_j (X[k_j].gc - Qobs_j)^2 with w_j = 1/(dQ/d2theta)^2,
    i.e. (to first order) the squared 2theta residuals.
    """
    n = qobs.shape[0]
    for a in range(npm):
        rvec[a] = 0.0
        for b in range(npm):
            nmat[a, b] = 0.0
    cnt = 0
    for j in range(n):
        k = assign[j]
        if k < 0:
            continue
        cnt += 1
        w = wobs[j]
        for a in range(npm):
            xa = X[k, a] * w
            rvec[a] += xa * qobs[j]
            for b in range(npm):
                nmat[a, b] += xa * X[k, b]
    if cnt < npm + 1:
        return False
    return solve_small(nmat, rvec, gc_out, npm)


# --------------------------------------------------------------------------
#  Local refinement of a promising cell
# --------------------------------------------------------------------------
@njit(cache=True)
def refine_cell(sysid, npar, p0, X, nh, qcut, maxkeep, tab_lo, tab_hi,
                tab_scale, qlo, qhi, tto, w2, iobs, sumi, lam, qobs, wobs,
                mode, ncyc, npolish, deltab, deltad, rng, ich,
                cand_k, cand_q, cand_n, used, stampbox, assign, assign_b,
                pbest, ptry, gc, gc2, cell, g6, nmat, rvec, gate):
    """Refine cell parameters p0 (in place result in pbest).

    mode 0: original McMaille Monte Carlo refinement (ncyc random single
            parameter moves, amplitude decreasing from deltab / deltad).
    mode 1: iterated least squares on the metric + short polish (npolish).
            The polish only changes Rp marginally, so it is skipped when
            the least squares result is above ``gate`` (hopeless cell).
    Returns (ok, Rp, Rp2, n_indexed) of the best cell.
    """
    for i in range(npar):
        pbest[i] = p0[i]
    if not params_to_gc(sysid, pbest, gc, cell, g6):
        return False, 1.0, 1.0, 0
    stampbox[0] += 1
    st, rpb, rp2b, nib = evaluate(gc, npar, X, nh, qcut, maxkeep, tab_lo,
                                  tab_hi, tab_scale, qlo, qhi, tto, w2, iobs,
                                  sumi, lam, 1.0, cand_k, cand_q, cand_n,
                                  used, stampbox[0], assign_b)
    if st != 0:
        return False, 1.0, 1.0, 0

    nstage = 1 if mode == 0 else 3
    for stage in range(nstage):
        if mode == 1 and stage == 1 and rpb > gate:
            break
        if mode == 1 and stage != 1:
            # ---- iterated least squares: assign -> solve -> re-assign ----
            for it in range(8):
                if not params_to_gc(sysid, pbest, gc, cell, g6):
                    break
                if not lsq_metric(npar, X, assign_b, qobs, wobs, gc2,
                                  nmat, rvec):
                    break
                if not gc_to_params(sysid, gc2, ptry, cell, g6):
                    break
                stampbox[0] += 1
                st, rp, rp2, ni = evaluate(gc2, npar, X, nh, qcut, maxkeep,
                                           tab_lo, tab_hi, tab_scale, qlo,
                                           qhi, tto, w2, iobs, sumi, lam,
                                           1.0, cand_k, cand_q, cand_n,
                                           used, stampbox[0], assign)
                if st == 0 and rp < rpb - 1e-10:
                    rpb = rp; rp2b = rp2; nib = ni
                    for i in range(npar):
                        pbest[i] = ptry[i]
                    for j in range(assign.shape[0]):
                        assign_b[j] = assign[j]
                else:
                    break
            continue
        # ---- stochastic polish (the McMaille refinement) ----
        nsteps = ncyc if mode == 0 else npolish
        cy = 1.1 * nsteps
        for it in range(nsteps):
            frac = 1.0 - it / cy
            i = int(rand01(rng, ich) * npar)
            if i >= npar:
                i = npar - 1
            for m in range(npar):
                ptry[m] = pbest[m]
            r = 2.0 * rand01(rng, ich) - 1.0
            if is_angle(sysid, i):
                ptry[i] = pbest[i] + deltad * frac * r
            else:
                ptry[i] = pbest[i] + deltab * frac * r
            if not params_to_gc(sysid, ptry, gc2, cell, g6):
                continue
            stampbox[0] += 1
            st, rp, rp2, ni = evaluate(gc2, npar, X, nh, qcut, maxkeep,
                                       tab_lo, tab_hi, tab_scale, qlo, qhi,
                                       tto, w2, iobs, sumi, lam, 1.0,
                                       cand_k, cand_q, cand_n, used,
                                       stampbox[0], assign)
            if st == 0 and rp <= rpb:
                rpb = rp; rp2b = rp2; nib = ni
                for m in range(npar):
                    pbest[m] = ptry[m]
                for j in range(assign.shape[0]):
                    assign_b[j] = assign[j]
    return True, rpb, rp2b, nib


# --------------------------------------------------------------------------
#  Proposal of a new value for one parameter inside the search box
# --------------------------------------------------------------------------
@njit(cache=True)
def propose(sysid, npar, cur, ip, pmin, pmax, vmin, vmax, rng, ich,
            cell):
    """Uniform draw of parameter ip in [pmin, pmax] subject to the volume
    window.  For lengths the volume is ~p**k, so the admissible interval is
    computed analytically (no wasted rejections).  Returns (ok, value)."""
    k = length_power(sysid, ip)
    if k > 0:
        params_to_cell(sysid, cur, cell)
        v = cell_volume(cell)
        if v <= 0.0:
            return False, 0.0
        r = v / cur[ip] ** k
        lo = (vmin / r) ** (1.0 / k)
        hi = (vmax / r) ** (1.0 / k)
        if lo < pmin[ip]:
            lo = pmin[ip]
        if hi > pmax[ip]:
            hi = pmax[ip]
        if lo > hi:
            return False, 0.0
        return True, lo + (hi - lo) * rand01(rng, ich)
    old = cur[ip]
    for t in range(8):
        val = pmin[ip] + (pmax[ip] - pmin[ip]) * rand01(rng, ich)
        cur[ip] = val
        params_to_cell(sysid, cur, cell)
        v = cell_volume(cell)
        if v >= vmin and v <= vmax:
            cur[ip] = old
            return True, val
    cur[ip] = old
    return False, 0.0


# --------------------------------------------------------------------------
#  Monte Carlo epoch: every chain runs `ntrial` trials
# --------------------------------------------------------------------------
@njit(cache=True, parallel=True, nogil=True)
def mc_epoch(sysid, X, nh, qcut, maxkeep, tab_lo, tab_hi, tab_scale,
             qlo, qhi, tto, w2, iobs, sumi, lam, qobs, wobs,
             pmin, pmax, vmin, vmax, nmax, nindtol, rmaxkeep, rp2max, rmi,
             escape, mode, ncyc, npolish, deltab, deltad,
             cur, old, rglob, nglob, rng, ntrial,
             sol_p, sol_rp, sol_rp2, sol_ni, sol_n, stats, stop,
             qmc_u0, aoff):
    """One epoch of the McMaille Monte Carlo for every chain.

    qmc_u0 >= 0 switches the cubic case (a single parameter, where the
    chain has no memory) to a golden-ratio Weyl sequence: the trials of all
    chains together are then evenly spread over the parameter range
    instead of being i.i.d. uniform (same cost, no gaps).
    """
    nch = cur.shape[0]
    npar = cur.shape[1]
    n = tto.shape[0]
    nsmax = sol_p.shape[1]
    for ch in prange(nch):
        cand_k = np.empty((n, MAXCAND), dtype=np.int64)
        cand_q = np.empty((n, MAXCAND), dtype=np.float64)
        cand_n = np.zeros(n, dtype=np.int64)
        used = np.zeros(nh, dtype=np.int64)
        stampbox = np.zeros(1, dtype=np.int64)
        assign = np.empty(n, dtype=np.int64)
        assign_b = np.empty(n, dtype=np.int64)
        pc = np.empty(npar)
        pb = np.empty(npar)
        ptry = np.empty(npar)
        gc = np.empty(npar)
        gc2 = np.empty(npar)
        cell = np.empty(6)
        g6 = np.empty(6)
        nmat = np.empty((npar, npar))
        rvec = np.empty(npar)
        for i in range(npar):
            pc[i] = cur[ch, i]
        tried = 0
        attempts = 0
        maxatt = 10 * ntrial + 1000
        nvol = 0
        nmany = 0
        nref = 0
        while tried < ntrial and attempts < maxatt:
            attempts += 1
            if stop[0] != 0:
                break
            ip = int(rand01(rng, ch) * npar)
            if ip >= npar:
                ip = npar - 1
            if sysid == CUBIC and qmc_u0 >= 0.0:
                lo = max(pmin[0], vmin ** (1.0 / 3.0))
                hi = min(pmax[0], vmax ** (1.0 / 3.0))
                tglob = ch + nch * (aoff[ch] + attempts - 1)
                u = (qmc_u0 + tglob * 0.6180339887498949) % 1.0
                ok = lo <= hi
                val = lo + (hi - lo) * u
            else:
                ok, val = propose(sysid, npar, pc, ip, pmin, pmax, vmin,
                                  vmax, rng, ch, cell)
            if not ok:
                nvol += 1
                continue
            saved = pc[ip]
            pc[ip] = val
            if not params_to_gc(sysid, pc, gc, cell, g6):
                pc[ip] = saved
                nvol += 1
                continue
            stampbox[0] += 1
            st, rp, rp2, ni = evaluate(gc, npar, X, nh, qcut, maxkeep, tab_lo,
                                       tab_hi, tab_scale, qlo, qhi, tto, w2,
                                       iobs, sumi, lam, 1.0, cand_k, cand_q,
                                       cand_n, used, stampbox[0], assign)
            if st != 0:
                pc[ip] = saved
                nmany += 1
                continue
            tried += 1
            if rp < rglob[ch] or ni > nglob[ch]:
                rglob[ch] = rp
                nglob[ch] = ni
                old[ch, ip] = pc[ip]
            if ni >= nmax:
                nref += 1
                okr, rpb, rp2b, nib = refine_cell(
                    sysid, npar, pc, X, nh, qcut, maxkeep, tab_lo, tab_hi,
                    tab_scale, qlo, qhi, tto, w2, iobs, sumi, lam, qobs, wobs,
                    mode, ncyc, npolish, deltab, deltad, rng, ch,
                    cand_k, cand_q, cand_n, used, stampbox, assign, assign_b,
                    pb, ptry, gc, gc2, cell, g6, nmat, rvec, 1.2 * rmaxkeep)
                rglob[ch] = 0.5
                nglob[ch] = 2 * n
                if okr:
                    for i in range(npar):
                        pc[i] = pb[i]
                        old[ch, i] = pb[i]
                    if rpb < rmaxkeep and rp2b < rp2max and \
                            n - nib <= nindtol:
                        s = sol_n[ch]
                        if s < nsmax:
                            for i in range(npar):
                                sol_p[ch, s, i] = pb[i]
                            sol_rp[ch, s] = rpb
                            sol_rp2[ch, s] = rp2b
                            sol_ni[ch, s] = nib
                            sol_n[ch] = s + 1
                        if rpb < rmi:
                            stop[0] = 1
            else:
                if rand01(rng, ch) > escape:
                    pc[ip] = old[ch, ip]
        for i in range(npar):
            cur[ch, i] = pc[i]
        stats[ch, 0] += tried
        stats[ch, 1] += nvol
        stats[ch, 2] += nmany
        stats[ch, 3] += nref
        stats[ch, 4] += attempts
        aoff[ch] += attempts


# --------------------------------------------------------------------------
#  Grid search epoch: worker w scans grid points [lo_w, hi_w)
# --------------------------------------------------------------------------
@njit(cache=True, parallel=True, nogil=True)
def grid_epoch(sysid, X, nh, qcut, maxkeep, tab_lo, tab_hi, tab_scale,
               qlo, qhi, tto, w2, iobs, sumi, lam, qobs, wobs,
               gmin, gstep, gcount, ordered_abc, vmin, vmax,
               nmax, nindtol, rmaxkeep, rp2max, rmi, mode, ncyc, npolish,
               deltab, deltad, rng, start, stop_index,
               sol_p, sol_rp, sol_rp2, sol_ni, sol_n, stats, stop):
    nw = rng.shape[0]
    npar = gmin.shape[0]
    n = tto.shape[0]
    nsmax = sol_p.shape[1]
    total = stop_index - start
    for w in prange(nw):
        lo = start + (total * w) // nw
        hi = start + (total * (w + 1)) // nw
        cand_k = np.empty((n, MAXCAND), dtype=np.int64)
        cand_q = np.empty((n, MAXCAND), dtype=np.float64)
        cand_n = np.zeros(n, dtype=np.int64)
        used = np.zeros(nh, dtype=np.int64)
        stampbox = np.zeros(1, dtype=np.int64)
        assign = np.empty(n, dtype=np.int64)
        assign_b = np.empty(n, dtype=np.int64)
        pc = np.empty(npar)
        pb = np.empty(npar)
        ptry = np.empty(npar)
        gc = np.empty(npar)
        gc2 = np.empty(npar)
        cell = np.empty(6)
        g6 = np.empty(6)
        nmat = np.empty((npar, npar))
        rvec = np.empty(npar)
        tried = 0
        nref = 0
        for idx in range(lo, hi):
            if stop[0] != 0:
                break
            r = idx
            for i in range(npar - 1, -1, -1):
                pc[i] = gmin[i] + gstep[i] * (r % gcount[i])
                r //= gcount[i]
            if ordered_abc and (pc[0] > pc[1] or pc[1] > pc[2]):
                continue
            params_to_cell(sysid, pc, cell)
            v = cell_volume(cell)
            if v < vmin or v > vmax:
                continue
            if not params_to_gc(sysid, pc, gc, cell, g6):
                continue
            stampbox[0] += 1
            st, rp, rp2, ni = evaluate(gc, npar, X, nh, qcut, maxkeep, tab_lo,
                                       tab_hi, tab_scale, qlo, qhi, tto, w2,
                                       iobs, sumi, lam, 1.0, cand_k, cand_q,
                                       cand_n, used, stampbox[0], assign)
            if st != 0:
                continue
            tried += 1
            if ni >= nmax:
                nref += 1
                okr, rpb, rp2b, nib = refine_cell(
                    sysid, npar, pc, X, nh, qcut, maxkeep, tab_lo, tab_hi,
                    tab_scale, qlo, qhi, tto, w2, iobs, sumi, lam, qobs, wobs,
                    mode, ncyc, npolish, deltab, deltad, rng, w,
                    cand_k, cand_q, cand_n, used, stampbox, assign, assign_b,
                    pb, ptry, gc, gc2, cell, g6, nmat, rvec, 1.2 * rmaxkeep)
                if okr and rpb < rmaxkeep and rp2b < rp2max and \
                        n - nib <= nindtol:
                    s = sol_n[w]
                    if s < nsmax:
                        for i in range(npar):
                            sol_p[w, s, i] = pb[i]
                        sol_rp[w, s] = rpb
                        sol_rp2[w, s] = rp2b
                        sol_ni[w, s] = nib
                        sol_n[w] = s + 1
                    if rpb < rmi:
                        stop[0] = 1
        stats[w, 0] += tried
        stats[w, 3] += nref


# --------------------------------------------------------------------------
#  Single (non parallel) evaluation helper used by the analysis code
# --------------------------------------------------------------------------
@njit(cache=True)
def evaluate_once(gc, X, nh, qcut, maxkeep, tab_lo, tab_hi, tab_scale,
                  qlo, qhi, tto, w2, iobs, sumi, lam, fac, assign):
    n = tto.shape[0]
    npm = gc.shape[0]
    cand_k = np.empty((n, MAXCAND), dtype=np.int64)
    cand_q = np.empty((n, MAXCAND), dtype=np.float64)
    cand_n = np.zeros(n, dtype=np.int64)
    used = np.zeros(nh, dtype=np.int64)
    return evaluate(gc, npm, X, nh, qcut, maxkeep, tab_lo, tab_hi, tab_scale,
                    qlo, qhi, tto, w2, iobs, sumi, lam, fac, cand_k, cand_q,
                    cand_n, used, 1, assign)
