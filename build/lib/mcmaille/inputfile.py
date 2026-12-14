# SPDX-License-Identifier: GPL-3.0-or-later
#
# McMaille-Py -- powder pattern indexing by Monte Carlo and grid search.
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 McMaille-Py contributors (Python port and optimisations)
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
        if ngrid in (0, 2):
            t, nr = rec.values(2, 'Ntests, Nruns')
            if t < 0:
                inp.ntests_scaled = True
                t = -t
            inp.ntests, inp.nruns = t, max(1, int(round(nr)))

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
        while len(vals) < ncol:          # continue on the next record
            if rec.eof():
                raise InputError('incomplete peak line: %r' % line.strip())
            more = [t for t in _SPLIT.split(rec.next_line().split('!')[0].strip()) if t]
            vals.extend(_fnum(t) for t in more[:ncol - len(vals)])
        if vals[0] >= 180.0:
            raise InputError('peak position >= 180 degrees: %r' % line.strip())
        pos.append(vals[0])
        inten.append(vals[1])
        wid.append(vals[2] if ncol == 3 else inp.w)
        if len(pos) > 100:
            raise InputError('maximum number of peaks is 100')
    if len(pos) < 3:
        raise InputError('at least 3 peak positions are needed (found %d)' % len(pos))

    if pos[1] < pos[0]:                       # d spacings
        inp.given_as_d = True
        conv = []
        for d in pos:
            x = lam / (2.0 * d)
            if x >= 1.0:
                raise InputError('d = %g too small for the wavelength' % d)
            conv.append(2.0 * math.degrees(math.asin(x)))
        pos = conv
    if inp.w < 0:
        wid = [x * (-inp.w) for x in wid]
    pos = [p + zero for p in pos]
    order = sorted(range(len(pos)), key=lambda i: pos[i])
    if order != list(range(len(pos))):
        inp.warnings.append('peak positions were not in increasing order; sorted')
    pos = [pos[i] for i in order]
    inten = [inten[i] for i in order]
    wid = [wid[i] for i in order]
    if any(i <= 0 for i in inten):
        inp.warnings.append('some intensities are <= 0')
    if inp.blackbox and len(pos) > 20:
        pos, inten, wid = pos[:20], inten[:20], wid[:20]
    inp.tth, inp.intensity, inp.width = pos, inten, wid
    return inp
