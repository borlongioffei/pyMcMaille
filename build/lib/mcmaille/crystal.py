# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Crystallographic helpers: crystal systems, reflection lists, metric
conversions, lattice centring, holohedral space groups and cell reduction."""
import itertools
import math
import os

import numpy as np

from . import kernels as K

SYSTEMS = {
    K.CUBIC: dict(name='cubic', short='cub', ncyc=200, hklfile='cub.hkl',
                  nhkl_per_peak=6, nhkl_cap=400, sym_factor=6.0,
                  pnames=('a',), rp_ratio=100.0),
    K.HEXAGONAL: dict(name='hexagonal', short='hex', ncyc=500,
                      hklfile='hex.hkl', nhkl_per_peak=12, nhkl_cap=800,
                      sym_factor=4.0, pnames=('a', 'c'), rp_ratio=1000.0),
    K.TETRAGONAL: dict(name='tetragonal', short='tet', ncyc=500,
                       hklfile='tet.hkl', nhkl_per_peak=12, nhkl_cap=800,
                       sym_factor=4.0, pnames=('a', 'c'), rp_ratio=1000.0),
    K.ORTHORHOMBIC: dict(name='orthorhombic', short='ort', ncyc=1000,
                         hklfile='ort.hkl', nhkl_per_peak=20, nhkl_cap=1000,
                         sym_factor=2.0, pnames=('a', 'b', 'c'),
                         rp_ratio=10000.0),
    K.MONOCLINIC: dict(name='monoclinic', short='mon', ncyc=2000,
                       hklfile='mon.hkl', nhkl_per_peak=20, nhkl_cap=1000,
                       sym_factor=1.0, pnames=('a', 'b', 'c', 'beta'),
                       rp_ratio=100000.0),
    K.TRICLINIC: dict(name='triclinic', short='tri', ncyc=5000,
                      hklfile='tri.hkl', nhkl_per_peak=20, nhkl_cap=1000,
                      sym_factor=1.0,
                      pnames=('a', 'b', 'c', 'alpha', 'beta', 'gamma'),
                      rp_ratio=100000.0),
    K.RHOMBOHEDRAL: dict(name='rhombohedral', short='rho', ncyc=500,
                         hklfile='rho.hkl', nhkl_per_peak=12, nhkl_cap=600,
                         sym_factor=6.0, pnames=('a', 'c'),
                         rp_ratio=1000.0),
}

SEARCH_ORDER = [K.CUBIC, K.HEXAGONAL, K.RHOMBOHEDRAL, K.TETRAGONAL,
                K.ORTHORHOMBIC, K.MONOCLINIC, K.TRICLINIC]

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')


# ---------------------------------------------------------------------------
#  Design matrices: Q(hkl) = X(hkl) . gc
# ---------------------------------------------------------------------------
def design_matrix(sysid, hkl):
    hkl = np.asarray(hkl, dtype=np.float64).reshape(-1, 3)
    h, k, l = hkl[:, 0], hkl[:, 1], hkl[:, 2]
    if sysid == K.CUBIC:
        cols = [h * h + k * k + l * l]
    elif sysid in (K.HEXAGONAL, K.RHOMBOHEDRAL):
        cols = [h * h + h * k + k * k, l * l]
    elif sysid == K.TETRAGONAL:
        cols = [h * h + k * k, l * l]
    elif sysid == K.ORTHORHOMBIC:
        cols = [h * h, k * k, l * l]
    elif sysid == K.MONOCLINIC:
        cols = [h * h, k * k, l * l, h * l]
    else:
        cols = [h * h, k * k, l * l, k * l, h * l, h * k]
    return np.ascontiguousarray(np.stack(cols, axis=1))


def full_design(hkl):
    hkl = np.asarray(hkl, dtype=np.float64).reshape(-1, 3)
    h, k, l = hkl[:, 0], hkl[:, 1], hkl[:, 2]
    return np.stack([h * h, k * k, l * l, k * l, h * l, h * k], axis=1)


# ---------------------------------------------------------------------------
#  Python wrappers of the conversions
# ---------------------------------------------------------------------------
def params_to_cell(sysid, p):
    cell = np.empty(6)
    K.params_to_cell(sysid, np.asarray(p, dtype=np.float64), cell)
    return cell


def cell_to_params(sysid, cell):
    p = np.empty(K.nparams(sysid))
    K.cell_to_params(sysid, np.asarray(cell, dtype=np.float64), p)
    return p


def cell_to_g6(cell):
    g6 = np.empty(6)
    if not K.cell_to_g6(np.asarray(cell, dtype=np.float64), g6):
        return None
    return g6


def g6_to_cell(g6):
    cell = np.empty(6)
    if not K.g6_to_cell(np.asarray(g6, dtype=np.float64), cell):
        return None
    return cell


def cell_to_gc(sysid, cell):
    g6 = cell_to_g6(cell)
    if g6 is None:
        return None
    gc = np.empty(K.nparams(sysid))
    K.g6_to_gc(sysid, g6, gc)
    return gc


def gc_to_cell(sysid, gc):
    g6 = np.empty(6)
    K.gc_to_g6(sysid, np.asarray(gc, dtype=np.float64), g6)
    return g6_to_cell(g6)


def volume(cell):
    return K.cell_volume(np.asarray(cell, dtype=np.float64))


def direct_basis(cell):
    """Cartesian basis vectors (rows) of a cell, a along x, b in xy."""
    a, b, c = cell[:3]
    al, be, ga = np.radians(cell[3:6])
    ax = np.array([a, 0.0, 0.0])
    bx = np.array([b * math.cos(ga), b * math.sin(ga), 0.0])
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cz = math.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
    return np.array([ax, bx, [cx, cy, cz]])


def basis_to_cell(basis):
    a, b, c = (np.linalg.norm(v) for v in basis)
    al = math.degrees(math.acos(np.clip(np.dot(basis[1], basis[2]) / (b * c), -1, 1)))
    be = math.degrees(math.acos(np.clip(np.dot(basis[0], basis[2]) / (a * c), -1, 1)))
    ga = math.degrees(math.acos(np.clip(np.dot(basis[0], basis[1]) / (a * b), -1, 1)))
    return np.array([a, b, c, al, be, ga])


def two_theta(q, lam):
    x = 0.5 * lam * np.sqrt(np.asarray(q, dtype=np.float64))
    with np.errstate(invalid='ignore'):
        return 2.0 * np.degrees(np.arcsin(np.where(x < 1.0, x, np.nan)))


def q_from_two_theta(tt, lam):
    return (2.0 * np.sin(np.radians(np.asarray(tt, dtype=np.float64)) / 2.0) / lam) ** 2


# ---------------------------------------------------------------------------
#  Lattice centring
# ---------------------------------------------------------------------------
CENTRING_TRANSLATIONS = {
    'P': [(0, 0, 0)],
    'A': [(0, 0, 0), (0, .5, .5)],
    'B': [(0, 0, 0), (.5, 0, .5)],
    'C': [(0, 0, 0), (.5, .5, 0)],
    'I': [(0, 0, 0), (.5, .5, .5)],
    'F': [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)],
    'R': [(0, 0, 0), (2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)],
}

# centring types worth testing in each system, in the McMaille order
SYSTEM_CENTRINGS = {
    K.CUBIC: ['I', 'F'],
    K.HEXAGONAL: [],
    K.RHOMBOHEDRAL: [],
    K.TETRAGONAL: ['I'],
    K.ORTHORHOMBIC: ['I', 'F', 'A', 'B', 'C'],
    K.MONOCLINIC: ['I', 'F', 'A', 'B', 'C'],
    K.TRICLINIC: ['I', 'F', 'A', 'B', 'C'],
}


def allowed_mask(hkl, centring):
    hkl = np.asarray(hkl, dtype=np.int64).reshape(-1, 3)
    h, k, l = hkl[:, 0], hkl[:, 1], hkl[:, 2]
    if centring == 'P':
        return np.ones(len(hkl), dtype=bool)
    if centring == 'I':
        return (h + k + l) % 2 == 0
    if centring == 'F':
        return ((h % 2) == (k % 2)) & ((k % 2) == (l % 2))
    if centring == 'A':
        return (k + l) % 2 == 0
    if centring == 'B':
        return (h + l) % 2 == 0
    if centring == 'C':
        return (h + k) % 2 == 0
    if centring == 'R':
        return (-h + k + l) % 3 == 0
    raise ValueError(centring)


# ---------------------------------------------------------------------------
#  Reflection lists
# ---------------------------------------------------------------------------
def read_hkl_file(path):
    """Read a McMaille .hkl file (first line = count, then h k l ...)."""
    rows = []
    with open(path) as f:
        lines = f.read().split('\n')
    for line in lines[1:]:
        t = line.split()
        if len(t) >= 3:
            rows.append((int(t[0]), int(t[1]), int(t[2])))
    return np.array(rows, dtype=np.int64)


def unique_positions(sysid, hkl):
    """Keep one hkl per distinct design row (one entry per line position)."""
    X = design_matrix(sysid, hkl)
    _, idx = np.unique(np.round(X).astype(np.int64), axis=0, return_index=True)
    return hkl[np.sort(idx)]


def _canonical_order(hkl):
    """Prefer 'nice' representatives: non-negative and small indices."""
    neg = (hkl < 0).sum(axis=1)
    mag = np.abs(hkl).sum(axis=1)
    return np.lexsort((-hkl[:, 2], -hkl[:, 1], -hkl[:, 0], mag, neg))


def enumerate_hkl(sysid, hmax, kmax, lmax):
    """All hkl in a box, one representative per line position."""
    hr = np.arange(-hmax, hmax + 1)
    kr = np.arange(-kmax, kmax + 1)
    lr = np.arange(-lmax, lmax + 1)
    hkl = np.array(np.meshgrid(hr, kr, lr, indexing='ij')).reshape(3, -1).T
    hkl = hkl[np.any(hkl != 0, axis=1)]
    if sysid == K.RHOMBOHEDRAL:
        hkl = hkl[allowed_mask(hkl, 'R')]
    hkl = hkl[_canonical_order(hkl)]
    return unique_positions(sysid, hkl)


def box_corners(sysid, pmin, pmax, npts):
    """Sample parameter sets on a regular grid spanning the search box."""
    axes = [np.linspace(lo, hi, npts if hi > lo else 1)
            for lo, hi in zip(pmin, pmax)]
    pts = np.array(list(itertools.product(*axes)))
    gcs = []
    for p in pts:
        gc = cell_to_gc(sysid, params_to_cell(sysid, p))
        if gc is not None:
            gcs.append(gc)
    return np.array(gcs)


def box_hkl_list(sysid, pmin, pmax, qcut, cap):
    """Box-adapted reflection list (default, see README).

    Only reflections that can fall below the Q cut-off for at least one
    cell of the search box are kept, ordered by the smallest Q they can
    take in the box (the same ordering idea as McMaille's .hkl files, which
    are sorted for a cell with a~b~c), and capped like the original lists.
    For a narrow box this gives a much shorter -- and complete -- list.
    """
    # |h| <= |a| sqrt(Q): exact bound; angles can reduce |a*|, keep margin
    p_hi = np.asarray(pmax, dtype=float)
    cellmax = params_to_cell(sysid, p_hi)
    sq = math.sqrt(qcut)
    hmax = int(math.ceil(cellmax[0] * sq * 1.05)) + (1 if sysid in (K.MONOCLINIC, K.TRICLINIC) else 0)
    kmax = int(math.ceil(cellmax[1] * sq * 1.05)) + (1 if sysid == K.TRICLINIC else 0)
    lmax = int(math.ceil(cellmax[2] * sq * 1.05)) + (1 if sysid in (K.MONOCLINIC, K.TRICLINIC) else 0)
    hmax, kmax, lmax = (min(x, 40) for x in (hmax, kmax, lmax))
    hkl = enumerate_hkl(sysid, hmax, kmax, lmax)
    X = design_matrix(sysid, hkl)
    npts = 3 if sysid == K.TRICLINIC else 5
    gcs = box_corners(sysid, pmin, pmax, npts)
    if len(gcs) == 0:
        return hkl[:cap]
    qmin = np.full(len(hkl), np.inf)
    for chunk in range(0, len(gcs), 256):
        qmin = np.minimum(qmin, (X @ gcs[chunk:chunk + 256].T).min(axis=1))
    keep = qmin <= qcut * 1.10
    hkl, qmin = hkl[keep], qmin[keep]
    order = np.argsort(qmin, kind='stable')
    return hkl[order][:cap]


def file_hkl_list(sysid, ndat, hkl_dir=None):
    """Original McMaille list from the .hkl file, truncated as in McMaille."""
    info = SYSTEMS[sysid]
    path = os.path.join(hkl_dir or DATA_DIR, info['hklfile'])
    hkl = read_hkl_file(path)
    n = min(ndat * info['nhkl_per_peak'], info['nhkl_cap'], len(hkl))
    return hkl[:n]


def nhkl_cap(sysid, ndat):
    info = SYSTEMS[sysid]
    return min(ndat * info['nhkl_per_peak'], info['nhkl_cap'])


def complete_lines(sysid, cell, qmax, centring='P', members=False):
    """All distinct line positions of a cell up to qmax (sorted by Q).

    Returns (q, hkl) with one representative hkl per position, or
    (q, hkl, groups) with ``members=True``, groups[i] being the array of all
    indices (metric equivalents, Friedel mates, accidental coincidences
    of the design row) that fall at position i.
    """
    sq = math.sqrt(qmax)
    hmax = int(cell[0] * sq) + 1
    kmax = int(cell[1] * sq) + 1
    lmax = int(cell[2] * sq) + 1
    hmax, kmax, lmax = (min(x, 60) for x in (hmax, kmax, lmax))
    hr = np.arange(-hmax, hmax + 1)
    kr = np.arange(-kmax, kmax + 1)
    lr = np.arange(-lmax, lmax + 1)
    hkl = np.array(np.meshgrid(hr, kr, lr, indexing='ij')).reshape(3, -1).T
    hkl = hkl[np.any(hkl != 0, axis=1)]
    g6 = cell_to_g6(cell)
    q = full_design(hkl) @ g6
    sel = q <= qmax * (1 + 1e-9)
    hkl, q = hkl[sel], q[sel]
    if centring != 'P':
        m = allowed_mask(hkl, centring)
        hkl, q = hkl[m], q[m]
    order = _canonical_order(hkl)
    hkl, q = hkl[order], q[order]
    X = np.round(design_matrix(sysid, hkl)).astype(np.int64)
    _, idx, inv = np.unique(X, axis=0, return_index=True, return_inverse=True)
    inv = inv.ravel()
    rep = np.sort(idx)
    qr, hr_ = q[rep], hkl[rep]
    order = np.argsort(qr, kind='stable')
    if not members:
        return qr[order], hr_[order]
    # group all members of each position, in the final order
    pos_of_unique = {int(inv[r]): i for i, r in enumerate(rep[order])}
    buckets = [[] for _ in range(len(rep))]
    for m, u in enumerate(inv):
        buckets[pos_of_unique[int(u)]].append(m)
    groups = [hkl[np.array(b)] for b in buckets]
    return qr[order], hr_[order], groups


def count_distinct(q_sorted, rel=1e-7):
    if len(q_sorted) == 0:
        return 0
    d = np.diff(q_sorted)
    return 1 + int(np.sum(d > rel * q_sorted[1:]))


# ---------------------------------------------------------------------------
#  Holohedral space groups (shown in the report and the results window)
# ---------------------------------------------------------------------------
_I3 = np.eye(3, dtype=int)
_GEN = {
    'inv': -_I3,
    '2z': np.diag([-1, -1, 1]),
    '2y': np.diag([-1, 1, -1]),
    '2x': np.diag([1, -1, -1]),
    '4z': np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]),
    '3xyz': np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]]),
    '6z': np.array([[1, -1, 0], [1, 0, 0], [0, 0, 1]]),
    '3z': np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]]),
    '2xy': np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]]),
}

HOLOHEDRY = {
    K.TRICLINIC: (['inv'], {'P': ('P -1', 2)}),
    K.MONOCLINIC: (['2y', 'inv'], {'P': ('P 1 2/m 1', 10),
                                   'C': ('C 1 2/m 1', 12),
                                   'A': ('A 1 2/m 1', 12),
                                   'I': ('I 1 2/m 1', 12),
                                   'B': ('B 1 2/m 1', 10),
                                   'F': ('F 1 2/m 1', 12)}),
    K.ORTHORHOMBIC: (['2z', '2y', 'inv'], {'P': ('P m m m', 47),
                                          'C': ('C m m m', 65),
                                          'A': ('A m m m', 65),
                                          'B': ('B m m m', 65),
                                          'I': ('I m m m', 71),
                                          'F': ('F m m m', 69)}),
    K.TETRAGONAL: (['4z', '2x', 'inv'], {'P': ('P 4/m m m', 123),
                                        'I': ('I 4/m m m', 139)}),
    K.HEXAGONAL: (['6z', '2xy', 'inv'], {'P': ('P 6/m m m', 191)}),
    K.RHOMBOHEDRAL: (['3z', '2xy', 'inv'], {'R': ('R -3 m :H', 166)}),
    K.CUBIC: (['4z', '3xyz', 'inv'], {'P': ('P m -3 m', 221),
                                     'I': ('I m -3 m', 229),
                                     'F': ('F m -3 m', 225)}),
}


def point_group(gens):
    ops = [_I3.copy()]
    frontier = [_I3.copy()]
    gm = [_GEN[g] for g in gens]
    while frontier:
        new = []
        for a in frontier:
            for g in gm:
                m = g @ a
                if not any(np.array_equal(m, o) for o in ops):
                    ops.append(m)
                    new.append(m)
        frontier = new
    return ops


def _fmt_frac(t):
    from fractions import Fraction
    t = t % 1.0
    if abs(t) < 1e-9:
        return ''
    f = Fraction(t).limit_denominator(12)
    return '+%d/%d' % (f.numerator, f.denominator)


def format_symop(m, t=(0, 0, 0)):
    out = []
    for i in range(3):
        s = ''
        for j, v in enumerate('xyz'):
            c = m[i, j]
            if c == 0:
                continue
            if c > 0:
                s += ('+' if s else '') + ('' if c == 1 else '%d' % c) + v
            else:
                s += '-' + ('' if c == -1 else '%d' % -c) + v
        s += _fmt_frac(t[i])
        out.append(s)
    return ','.join(out)


def space_group(sysid, centring):
    gens, table = HOLOHEDRY[sysid]
    if sysid == K.RHOMBOHEDRAL:
        centring = 'R'
    name, number = table.get(centring, table.get('P', (None, None)))
    if name is None:
        name, number = table[centring]
    ops = point_group(gens)
    symops = []
    for t in CENTRING_TRANSLATIONS[centring if centring in table else 'P']:
        for m in ops:
            symops.append(format_symop(m, t))
    return name, number, symops


# ---------------------------------------------------------------------------
#  Cell reduction (used for triclinic cells and for comparing lattices)
# ---------------------------------------------------------------------------
def reduced_basis(cell, centring='P', nmax=3):
    """Three shortest non-coplanar lattice vectors (Buerger-type reduced
    primitive cell), returned as a right-handed basis with all angles
    either < 90 or >= 90 deg (Niggli convention for the signs)."""
    B = direct_basis(cell)
    gens = [B[0], B[1], B[2]]
    for t in CENTRING_TRANSLATIONS[centring][1:]:
        gens.append(np.asarray(t) @ B)
    G = np.array(gens)
    rng = range(-nmax, nmax + 1)
    vecs = []
    for coef in itertools.product(rng, repeat=3):
        base = coef[0] * B[0] + coef[1] * B[1] + coef[2] * B[2]
        vecs.append(base)
        for t in G[3:]:
            vecs.append(base + t)
    vecs = np.array(vecs)
    norms = np.linalg.norm(vecs, axis=1)
    order = np.argsort(norms)
    chosen = []
    for i in order:
        if norms[i] < 1e-8:
            continue
        v = vecs[i]
        if len(chosen) == 0:
            chosen.append(v)
        elif len(chosen) == 1:
            if np.linalg.norm(np.cross(chosen[0], v)) > 1e-6 * norms[i] * np.linalg.norm(chosen[0]):
                chosen.append(v)
        else:
            if abs(np.dot(np.cross(chosen[0], chosen[1]), v)) > 1e-6 * norms[i] ** 3:
                chosen.append(v)
                break
    a, b, c = chosen
    # sign convention: all dot products of the same sign (Niggli type I/II)
    tol = 1e-9 * np.dot(a, a)
    ab, ac, bc = np.dot(a, b), np.dot(a, c), np.dot(b, c)
    if ab * ac * bc > tol ** 3:     # type I: all angles acute
        if np.dot(a, b) < 0:
            b = -b
        if np.dot(a, c) < 0:
            c = -c
    else:                           # type II: all angles >= 90
        if np.dot(a, b) > tol:
            b = -b
        if np.dot(a, c) > tol:
            c = -c
        if np.dot(b, c) > tol:
            if abs(np.dot(a, b)) <= tol:
                b = -b
            elif abs(np.dot(a, c)) <= tol:
                c = -c
    basis = np.array([a, b, c])
    if np.linalg.det(basis) < 0:
        basis = -basis
    return basis


def reduced_cell(cell, centring='P'):
    return basis_to_cell(reduced_basis(cell, centring))


def reduce_monoclinic(cell):
    """Monoclinic P cell (b unique): shortest pair of vectors in the ac net
    (Gauss reduction) with beta >= 90 deg; the labelling closest to the
    input cell is kept."""
    a, b, c, al, be, ga = cell
    br = math.radians(be)
    u = np.array([a, 0.0])
    v = np.array([c * math.cos(br), c * math.sin(br)])
    for _ in range(100):
        if np.dot(u, u) > np.dot(v, v):
            u, v = v, u
        m = round(np.dot(u, v) / np.dot(u, u))
        if m == 0:
            break
        v = v - m * u
    best = None
    for p, q in ((u, v), (v, u)):
        la, lc = np.linalg.norm(p), np.linalg.norm(q)
        bet = math.degrees(math.acos(np.clip(np.dot(p, q) / (la * lc), -1, 1)))
        if bet < 90.0:
            bet = 180.0 - bet
        d = abs(la - a) + abs(lc - c) + 0.1 * abs(bet - be)
        if best is None or d < best[0]:
            best = (d, la, lc, bet)
    _, la, lc, bet = best
    return np.array([la, b, lc, 90.0, bet, 90.0])


def standard_monoclinic_c(cell, centring):
    """Centred monoclinic cell (b unique) -> standard C setting with the
    shortest c compatible with the C centring and beta >= 90 deg.

    I (cell choice 3) -> C: a' = -(a + c), c' = a;  A -> C: swap a and c
    (with b -> -b to keep a right-handed cell)."""
    B = direct_basis(cell)
    a, b, c = B
    if centring == 'I':
        a, c = -(a + c), a.copy()
    elif centring == 'A':
        a, c = c.copy(), a.copy()
        b = -b
    # c -> c + n a keeps the C centring (1/2,1/2,0)
    for _ in range(50):
        n = round(np.dot(a, c) / np.dot(a, a))
        if n == 0:
            break
        c = c - n * a
    nc = basis_to_cell(np.array([a, b, c]))
    if nc[4] < 90.0:
        nc[4] = 180.0 - nc[4]
    nc[3] = nc[5] = 90.0
    return nc, 'C'


def lattice_key(cell, centring='P'):
    """Setting-independent description of a lattice: sorted lengths of the
    reduced primitive basis and the primitive volume."""
    try:
        rc = reduced_cell(cell, centring)
    except Exception:
        rc = np.asarray(cell, dtype=float)
    return np.array(sorted(rc[:3]) + [volume(rc)])


def same_key(k1, k2, rel_len=1 / 500.0, rel_vol=1 / 300.0):
    return (np.all(np.abs(k1[:3] - k2[:3]) <= rel_len * k2[:3])
            and abs(k1[3] - k2[3]) <= rel_vol * k2[3])
