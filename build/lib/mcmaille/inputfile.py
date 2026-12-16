# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Reader for McMaille ``.dat`` parameter files (unchanged format).

Manual mode::

    Title
    Wavelength  Zeropoint  Ngrid
    Symmetry codes (6 integers: cub hex/rho tet ort mon tri)
    W  Nind
    Pmin Pmax Vmin Vmax Rmin Rmax Rmaxref
    [12 limits a b c alpha beta gamma  -- only if Pmin < 0]
    [Spar Sang                         -- only if Ngrid = 1 or 2]
    [Ntests Nruns                      -- only if Ngrid = 0 or 2]
    2theta (or d) Intensity [W]        -- one peak per line

Black box mode (Ngrid = 3, -3 or 4)::

    Title
    Wavelength  Zeropoint  Ngrid
    2theta (or d) Intensity

Lines starting with ``!`` are comments.  Values are read like FORTRAN
list-directed input: a READ may continue on the next line, and anything
after the needed values on a line is ignored.
"""
from dataclasses import dataclass, field
import math
import re
from typing import List, Optional


class InputError(ValueError):
    pass


@dataclass
class McMailleInput:
    path: str
    title: str = ''
    wavelength: float = 1.54056
    zero: float = 0.0
    ngrid: int = 3
    verbose: bool = False
    blackbox: bool = False
    blackbox_grid: bool = False
    no_triclinic: bool = False
    nsys: List[int] = field(default_factory=lambda: [1, 1, 1, 1, 1, 1])
    w: float = 0.3
    nind: int = 3
    pmin: float = 2.0
    pmax: float = 30.0
    vmin: float = 8.0
    vmax: float = 27000.0
    rmin: float = 0.02
    rmax: float = 0.15
    rmaxref: float = 0.40
    rmax_dynamic: bool = False
    limits: Optional[List[float]] = None     # 12 values when Pmin < 0
    spar: float = 0.02
    sang: float = 0.05
    ntests: float = 0.0
    nruns: int = 1
    ntests_scaled: bool = False              # Ntests given negative
    tth: List[float] = field(default_factory=list)   # zero corrected
    intensity: List[float] = field(default_factory=list)
    width: List[float] = field(default_factory=list)  # full widths W
    given_as_d: bool = False
    # all peaks of the file as read (positions before d->2theta conversion
    # and zero correction, widths as given when W < 0), sorted by 2theta
    raw_pos: List[float] = field(default_factory=list)
    raw_intensity: List[float] = field(default_factory=list)
    raw_width: List[float] = field(default_factory=list)
    systems: List[int] = field(default_factory=list)   # crystal systems to search
    raw_lines: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


_SPLIT = re.compile(r'[\s,]+')


def _fnum(tok):
    tok = tok.strip().replace('D', 'E').replace('d', 'e')
    return float(tok)


class _Records:
    """Sequential record reader with FORTRAN list-directed semantics."""

    def __init__(self, lines):
        self.lines = lines
        self.pos = 0

    def eof(self):
        return self.pos >= len(self.lines)

    def next_line(self):
        if self.eof():
            raise EOFError
        line = self.lines[self.pos]
        self.pos += 1
        return line

    def values(self, n, what):
        out = []
        while len(out) < n:
            try:
                line = self.next_line()
            except EOFError:
                raise InputError('unexpected end of file while reading %s' % what)
            line = line.split('!')[0]            # tolerate inline comments
            toks = [t for t in _SPLIT.split(line.strip()) if t]
            stop = False
            for t in toks:
                if t.startswith('/'):
                    stop = True
                    break
                try:
                    out.append(_fnum(t))
                except ValueError:
                    raise InputError('cannot read %s: bad value %r in line %r'
                                     % (what, t, line.strip()))
                if len(out) == n:
                    break
            if stop:
                break
        if len(out) < n:
            raise InputError('not enough values for %s' % what)
        return out


def read_input(path):
    with open(path, 'r', encoding='latin-1') as f:
        raw = f.read().splitlines()
    lines = [ln.rstrip('\r\n') for ln in raw if not ln.lstrip().startswith('!')]
    if not lines:
        raise InputError('empty input file')
    inp = McMailleInput(path=path, raw_lines=raw)
    inp.title = lines[0].strip()
    rec = _Records(lines[1:])

    lam, zero, ngrid = rec.values(3, 'wavelength, zeropoint, Ngrid')
    ngrid = int(round(ngrid))
    if lam < 0:
        inp.verbose = True
        lam = -lam
    if lam <= 0:
        raise InputError('wavelength must be non-zero')
    inp.wavelength, inp.zero = lam, zero
    if ngrid == -3:
        inp.no_triclinic = True
        ngrid = 3
    if ngrid == 4:
        inp.blackbox_grid = True
        ngrid = 3
    if ngrid not in (0, 1, 2, 3):
        raise InputError('unknown Ngrid parameter %d' % ngrid)
    inp.ngrid = ngrid
    inp.blackbox = ngrid == 3

    if inp.blackbox:
        inp.nsys = [1, 1, 1, 1, 1, 0 if inp.no_triclinic else 1]
        inp.nind = 3
        inp.w = 0.30 * lam / 1.54056
        inp.pmin, inp.pmax, inp.vmin, inp.vmax = 2.0, 30.0, 8.0, 27000.0
        inp.rmin, inp.rmax, inp.rmaxref = 0.02, 0.15, 0.40
        inp.spar, inp.sang = 0.02, 0.05
    else:
        inp.nsys = [int(round(v)) for v in rec.values(6, 'symmetry codes')]
        w, nind = rec.values(2, 'W, Nind')
        inp.w, inp.nind = w, int(round(nind))
        (inp.pmin, inp.pmax, inp.vmin, inp.vmax, inp.rmin, inp.rmax,
         inp.rmaxref) = rec.values(7, 'Pmin, Pmax, Vmin, Vmax, Rmin, Rmax, Rmaxref')
        if inp.pmin < 0:
            inp.limits = rec.values(12, 'the 12 parameter limits')
        if inp.rmax < 0:
            inp.rmax_dynamic = True
            inp.rmax = -inp.rmax
        if ngrid in (1, 2):
            inp.spar, inp.sang = rec.values(2, 'Spar, Sang')
            check_grid_steps(inp.spar, inp.sang, ngrid)
        if ngrid in (0, 2):
            t, nr = rec.values(2, 'Ntests, Nruns')
            check_mc_tests(t, nr, ngrid)
            if t < 0:
                inp.ntests_scaled = True
                t = -t
            inp.ntests, inp.nruns = t, int(round(nr))

    # ---- peak list ----
    ncol = 3 if inp.w < 0 else 2
    pos, inten, wid = [], [], []
    while not rec.eof():
        line = rec.next_line()
        body = line.split('!')[0]
        toks = [t for t in _SPLIT.split(body.strip()) if t]
        if not toks:
            continue
        vals = []
        try:
            for t in toks[:ncol]:
                vals.append(_fnum(t))
        except ValueError:
            raise InputError('bad peak line: %r' % line.strip())
        if inp.blackbox and len(toks) >= 6:
            try:
                [_fnum(t) for t in toks]
            except ValueError:
                pass
            else:
                raise InputError('%r looks like a line of the manual modes (symmetry '
                                 'codes or limits); in black box mode, Ngrid 3, -3 or 4, '
                                 'the peak list must follow the wavelength line directly'
                                 % line.strip())
        while len(vals) < ncol:          # continue on the next record
            if rec.eof():
                raise InputError('incomplete peak line: %r' % line.strip())
            more = [t for t in _SPLIT.split(rec.next_line().split('!')[0].strip()) if t]
            vals.extend(_fnum(t) for t in more[:ncol - len(vals)])
        if not 0.0 < vals[0] < 180.0:
            hint = ('  (in black box mode, Ngrid 3, -3 or 4, the peak list must '
                    'follow the wavelength line directly)' if inp.blackbox else '')
            raise InputError('peak position must be > 0 and < 180 degrees: %r%s'
                             % (line.strip(), hint))
        pos.append(vals[0])
        inten.append(vals[1])
        wid.append(vals[2] if ncol == 3 else inp.w)
        if len(pos) > 100:
            raise InputError('maximum number of peaks is 100')
    if len(pos) < 3:
        raise InputError('at least 3 peak positions are needed (found %d)' % len(pos))

    rawp = list(pos)
    if pos[1] < pos[0]:                       # d spacings
        inp.given_as_d = True
        conv = []
        for d in pos:
            x = lam / (2.0 * d)
            if x >= 1.0:
                raise InputError('d = %g too small for the wavelength' % d)
            conv.append(2.0 * math.degrees(math.asin(x)))
        pos = conv
    raw_pos = list(rawp)
    raw_wid = list(wid)
    if inp.w < 0:
        wid = [x * (-inp.w) for x in wid]
    pos = [p + zero for p in pos]
    order = sorted(range(len(pos)), key=lambda i: pos[i])
    if order != list(range(len(pos))):
        inp.warnings.append('peak positions were not in increasing order; sorted')
    pos = [pos[i] for i in order]
    inten = [inten[i] for i in order]
    wid = [wid[i] for i in order]
    inp.raw_pos = [raw_pos[i] for i in order]
    inp.raw_intensity = list(inten)
    inp.raw_width = [raw_wid[i] for i in order]
    if any(i <= 0 for i in inten):
        inp.warnings.append('some intensities are <= 0')
    if inp.blackbox and len(pos) > 20:
        pos, inten, wid = pos[:20], inten[:20], wid[:20]
    inp.tth, inp.intensity, inp.width = pos, inten, wid
    inp.systems = systems_from_codes(inp)
    return inp


_LINE_ORDER = {0: '"Ntests Nruns"', 1: '"Spar Sang"',
               2: '"Spar Sang" and then "Ntests Nruns"'}


def check_grid_steps(spar, sang, ngrid=1):
    """Spar (A) and Sang (deg) must be plausible grid steps."""
    if 0.0 < spar <= 2.0 and 0.0 < sang <= 10.0:
        return
    raise InputError(
        'Spar = %g A and Sang = %g deg are not grid steps (usual values: Spar 0.01-0.3 A, '
        'Sang 0.05-0.2 deg; limits: 0 < Spar <= 2, 0 < Sang <= 10).  With Ngrid = %d the '
        'line after the limits must be %s - is this the "Ntests Nruns" line of a Monte '
        'Carlo input?' % (spar, sang, ngrid, _LINE_ORDER[ngrid]))


def check_mc_tests(ntests, nruns, ngrid=0):
    """Ntests and Nruns must be whole numbers, |Ntests| >= 1, Nruns >= 1."""
    ok = (abs(ntests) >= 1 and abs(ntests - round(ntests)) < 1e-6 and nruns >= 1
          and abs(nruns - round(nruns)) < 1e-6)
    if ok:
        return
    hint = (' - is this the "Spar Sang" line of a grid search input?' if abs(ntests) < 1
            else ' - is a line missing, so that a peak was read instead?')
    raise InputError(
        'Ntests = %g and Nruns = %g: both must be whole numbers, |Ntests| >= 1 and '
        'Nruns >= 1.  With Ngrid = %d the line after the limits must be %s%s'
        % (ntests, nruns, ngrid, _LINE_ORDER[ngrid], hint))


def systems_from_codes(inp):
    """Crystal systems to search, from the McMaille symmetry codes.

    The second code may be 1 (hexagonal), 2 (rhombohedral) or, as an
    extension of pyMcMaille, 3 (both)."""
    from . import kernels as K
    if inp.blackbox:
        out = [K.CUBIC, K.HEXAGONAL, K.RHOMBOHEDRAL, K.TETRAGONAL,
               K.ORTHORHOMBIC, K.MONOCLINIC]
        if not inp.no_triclinic:
            out.append(K.TRICLINIC)
        return out
    n = inp.nsys
    out = []
    if n[0]:
        out.append(K.CUBIC)
    if n[1] in (1, 3):
        out.append(K.HEXAGONAL)
    if n[1] in (2, 3):
        out.append(K.RHOMBOHEDRAL)
    if n[2]:
        out.append(K.TETRAGONAL)
    if n[3]:
        out.append(K.ORTHORHOMBIC)
    if n[4]:
        out.append(K.MONOCLINIC)
    if n[5]:
        out.append(K.TRICLINIC)
    return out


def peaks_to_tth(inp, raw_pos, wavelength, zero, given_as_d):
    """Positions as read -> 2theta (deg) with the zero point added."""
    out = []
    for p in raw_pos:
        if given_as_d:
            x = wavelength / (2.0 * p)
            if x >= 1.0:
                raise InputError('d = %g too small for the wavelength' % p)
            p = 2.0 * math.degrees(math.asin(x))
        out.append(p + zero)
    return out


def write_input(path, inp, include=None):
    """Write a McMaille .dat file from an input object.  Peaks not in
    `include` (indices into the raw peak list) are written as comments."""
    from . import kernels as K
    if include is None:
        include = range(len(inp.raw_pos))
    include = set(include)
    sysset = set(inp.systems)
    from . import CREDIT_LINE
    lines = ['! written by ' + CREDIT_LINE, inp.title or 'pyMcMaille',
             '! Wavelength, zeropoint, Ngrid']
    if inp.blackbox:
        ng = 4 if inp.blackbox_grid else (-3 if inp.no_triclinic else 3)
        lines.append('%.6f %.5f %d' % (inp.wavelength, inp.zero, ng))
    else:
        lines.append('%.6f %.5f %d' % (inp.wavelength, inp.zero, inp.ngrid))
        hexcode = (1 if K.HEXAGONAL in sysset else 0) + \
                  (2 if K.RHOMBOHEDRAL in sysset else 0)
        codes = [int(K.CUBIC in sysset), hexcode, int(K.TETRAGONAL in sysset),
                 int(K.ORTHORHOMBIC in sysset), int(K.MONOCLINIC in sysset),
                 int(K.TRICLINIC in sysset)]
        lines += ['! Codes for symmetry (cub hex/rho tet ort mon tri;'
                  ' 3 = hexagonal + rhombohedral)',
                  ' '.join(str(c) for c in codes),
                  '! W, Nind', '%g %d' % (inp.w, inp.nind),
                  '! Pmin, Pmax, Vmin, Vmax, Rmin, Rmax, Rmaxref']
        if inp.limits is not None:
            lines.append('-1. 0. %g %g %g %g %g' % (inp.vmin, inp.vmax, inp.rmin,
                         -inp.rmax if inp.rmax_dynamic else inp.rmax, inp.rmaxref))
            lines += ['! a_min a_max b_min b_max c_min c_max alpha_min alpha_max'
                      ' beta_min beta_max gamma_min gamma_max',
                      ' '.join('%g' % x for x in inp.limits)]
        else:
            lines.append('%g %g %g %g %g %g %g' % (inp.pmin, inp.pmax, inp.vmin,
                         inp.vmax, inp.rmin,
                         -inp.rmax if inp.rmax_dynamic else inp.rmax, inp.rmaxref))
        if inp.ngrid in (1, 2):
            lines += ['! Spar Sang', '%g %g' % (inp.spar, inp.sang)]
        if inp.ngrid in (0, 2):
            lines += ['! Ntests, Nruns', '%d %d' % (
                round(-inp.ntests if inp.ntests_scaled else inp.ntests), inp.nruns)]
    lines.append('!  %s   Intensity%s' % ('d(A)' if inp.given_as_d else '2-theta',
                                         '   Width' if inp.w < 0 else ''))
    for i, (p, it, wd) in enumerate(zip(inp.raw_pos, inp.raw_intensity, inp.raw_width)):
        txt = '%.5f %.4f' % (p, it) + ((' %.4f' % wd) if inp.w < 0 else '')
        lines.append(txt if i in include else '! ' + txt + '   (excluded)')
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
