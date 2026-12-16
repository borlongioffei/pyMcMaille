# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Output files: readable report, CSV table of all proposals, CHEKCELL .ckm
list and the black-box -new.dat file.  The report and the .dat file carry the
credit line of pyMcMaille; the CSV and .ckm files keep a bare machine format."""
import csv
import datetime
import math
import os

import numpy as np

from . import (AFFILIATION, AUTHOR, CITE_ORIGINAL, CITE_SOFTWARE, CREDIT_LINE,
               FULL_NAME, ORIGINAL_AUTHOR, ORIGINAL_URL, REPOSITORY)
from . import crystal as C
from . import kernels as K

SYS_NAMES = {k: v['name'] for k, v in C.SYSTEMS.items()}
LINE = '=' * 100
THIN = '-' * 100


# ---------------------------------------------------------------------------
#  Number formatting with esd in parentheses, e.g. 14.4690(18)
# ---------------------------------------------------------------------------
def fmt_esd(value, esd, max_dec=5):
    if not esd or esd <= 0 or not math.isfinite(esd):
        return ('%.' + str(max_dec) + 'f') % value
    dec = max(0, min(max_dec, int(-math.floor(math.log10(esd))) + 1))
    e = int(round(esd * 10 ** dec))
    if e >= 20 and dec > 0:            # keep one or two significant digits
        dec -= 1
        e = int(round(esd * 10 ** dec))
    return '%.*f(%d)' % (dec, value, e)


def _cell_fixed(sysid):
    """Which of the 6 cell parameters are free (True) for the esd."""
    if sysid == K.CUBIC:
        return [True, False, False, False, False, False]
    if sysid in (K.HEXAGONAL, K.RHOMBOHEDRAL, K.TETRAGONAL):
        return [True, False, True, False, False, False]
    if sysid == K.ORTHORHOMBIC:
        return [True, True, True, False, False, False]
    if sysid == K.MONOCLINIC:
        return [True, True, True, False, True, False]
    return [True] * 6


def value_sigma(value, sigma):
    """Value and sigma as strings, sigma with 2 significant digits and the
    value rounded to the same decimal place."""
    if not (sigma and math.isfinite(sigma) and sigma > 0):
        return '%.5f' % value, '-', 5
    dec = max(0, 1 - int(math.floor(math.log10(sigma))))
    return '%.*f' % (dec, value), '%.*f' % (dec, sigma), dec


_PNAMES = ('a', 'b', 'c', 'alpha', 'beta', 'gamma')
_UNITS = ('A', 'A', 'A', 'deg', 'deg', 'deg', 'A^3', 'deg')


def free_parameters(sysid):
    return [i for i, f in enumerate(_cell_fixed(sysid)) if f]


def _volume_uncorrelated(sysid, cell, esd):
    """sigma(V) if the errors of the free cell parameters were independent
    (for comparison only)."""
    free = free_parameters(sysid)

    def vol(x):
        c = np.array(cell, dtype=float)
        for k, i in enumerate(free):
            c[i] = x[k]
        if sysid == K.CUBIC:
            c[1] = c[2] = c[0]
        elif sysid in (K.HEXAGONAL, K.RHOMBOHEDRAL, K.TETRAGONAL):
            c[1] = c[0]
        return C.volume(c)
    x0 = np.array([cell[i] for i in free])
    s2 = 0.0
    for k, i in enumerate(free):
        h = 1e-6 * max(abs(x0[k]), 1e-6)
        xp, xm = x0.copy(), x0.copy()
        xp[k] += h
        xm[k] -= h
        s2 += ((vol(xp) - vol(xm)) / (2 * h) * esd[i]) ** 2
    return math.sqrt(s2)


def uncertainty_lines(sysid, a, wavelength=None, wavelength_esd=0.0):
    """The uncertainty table of a refined cell (list of report lines)."""
    L = []
    w = L.append
    if not a.get('nref'):
        w('  UNCERTAINTIES: not determined (the final refinement did not run).')
        return L
    if a['dof'] < 1 or not math.isfinite(a['sigma_tt']):
        w('  UNCERTAINTIES: not determined - %d indexed peaks for %d parameters, no '
          'redundancy.' % (a['nref'], a['nparam']))
        return L
    t = a['t95']
    w('  UNCERTAINTIES  (least squares on 2theta: %d peaks, %d parameters, %d degrees of '
      'freedom,' % (a['nref'], a['nparam'], a['dof']))
    w('                  sigma(2theta) = %.4f deg estimated from the residuals%s)'
      % (a['sigma_tt'], '; weights 1/W_i^2' if a.get('weighted') else ''))
    w('     parameter            value       sigma   rel.sigma     95%% interval (t = %.2f)'
      '      jackknife' % t)
    free = free_parameters(sysid)
    rows = [(i, _PNAMES[i], a['cell'][i], a['esd'][i]) for i in free]
    rows.append((6, 'V', a['volume'], a['volume_esd']))
    if a['zero_refined']:
        rows.append((7, 'zero', a['zero'], a['zero_esd']))
    jk = a.get('jack_esd')
    for idx, name, val, sg in rows:
        vs, ss, dec = value_sigma(val, sg)
        rel = ('%7.3f %%' % (100 * sg / abs(val))) if idx != 7 and val else '      -  '
        lo, hi = val - t * sg, val + t * sg
        js = value_sigma(0.0, jk[idx])[1] if jk is not None and math.isfinite(jk[idx]) else '-'
        w('     %-12s %12s  %10s  %s   %12s .. %-12s   %s'
          % ('%s (%s)' % (name, _UNITS[idx]), vs, ss, rel, '%.*f' % (dec, lo),
             '%.*f' % (dec, hi), js))
    # the volume
    cov = a.get('cov')
    if cov is not None and np.all(np.isfinite(cov)):
        vu = _volume_uncorrelated(sysid, a['cell'], a['esd'])
        w('  sigma(V) = %.3g A^3 (%.3f %%) is propagated from the full covariance matrix, '
          'correlations included;' % (a['volume_esd'], 100 * a['volume_esd'] / a['volume']))
        w('  with independent errors on the cell parameters it would be %.3g A^3.' % vu)
        idxs = free + [6] + ([7] if a['zero_refined'] else [])
        sd = np.sqrt(np.diag(cov))
        pairs = []
        for m, i in enumerate(idxs):
            for j in idxs[m + 1:]:
                if sd[i] > 0 and sd[j] > 0 and 6 not in (i, j):
                    pairs.append((cov[i, j] / (sd[i] * sd[j]), i, j))
        pairs = [p for p in pairs if abs(p[0]) >= 0.5]
        pairs.sort(key=lambda p: -abs(p[0]))
        if pairs:
            names = _PNAMES + ('V', 'zero')
            w('  largest correlations: ' + ', '.join('%s-%s %+.2f' % (names[i], names[j], r)
                                                    for r, i, j in pairs[:5]))
    if not a['zero_refined']:
        w('  The zero shift is fixed (not refined): the sigmas above assume it is exact.')
        dz = a.get('dzero')
        if dz is not None:
            w('  An error of 0.01 deg on the zero point would change a by %+.2g A and V by '
              '%+.3g A^3 (dV/dzero = %.4g A^3/deg).' % (0.01 * dz[0], 0.01 * dz[6], dz[6]))
    inf = a.get('influence')
    if inf:
        msg = ('  most influential peak: #%d (%s): leaving it out changes V by %+.3g A^3 '
               '(%.1f sigma)' % (inf['peak'], ' '.join(str(x) for x in inf['hkl']),
                                 inf['dV'], inf['nsig']))
        w(msg)
        if inf['nsig'] > 3.0:
            w('  WARNING: a single peak moves the volume by more than 3 sigma - check its '
              'position and its indexing.')
    if jk is not None and a['volume_esd'] > 0 and jk[6] > 2.5 * a['volume_esd']:
        w('  WARNING: the jackknife sigma(V) is %.1f times the least-squares value: the '
          'result depends on a few peaks.' % (jk[6] / a['volume_esd']))
    if wavelength_esd and wavelength:
        rel = wavelength_esd / wavelength
        w('  wavelength esd %.5f A (systematic, not in the table): adds %.4f %% to a, b, c '
          '(%.2g A on a)' % (wavelength_esd, 100 * rel, rel * a['cell'][0]))
        w('  and %.4f %% to V (%.3g A^3); total sigma(V) = %.3g A^3. Angles are not affected.'
          % (300 * rel, 3 * rel * a['volume'], math.hypot(a['volume_esd'], 3 * rel * a['volume'])))
    return L


def cell_strings(sysid, a):
    cell, esd = a['cell'], a['esd']
    free = _cell_fixed(sysid)
    out = []
    for i in range(6):
        if i < 3:
            e = esd[i] if (free[i] or sysid in (K.CUBIC, K.HEXAGONAL, K.RHOMBOHEDRAL,
                                                K.TETRAGONAL)) else 0.0
            out.append(fmt_esd(cell[i], e, 5))
        else:
            if free[i]:
                out.append(fmt_esd(cell[i], esd[i], 4))
            else:
                out.append('%g' % round(cell[i], 6))
    return out


def _hkl_str(h):
    return ' '.join('%3d' % x for x in h)


# ---------------------------------------------------------------------------
#  Report
# ---------------------------------------------------------------------------
def write_report(path, inp, prob, opts, plan_reports, ranked, best,
                 elapsed, log, interrupted, store, two_phase=None, auto=None):
    now = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    L = []
    w = L.append
    w(LINE)
    w(' %s  --  powder pattern indexing by Monte Carlo and grid search' % FULL_NAME)
    w(' Developed by %s, %s' % (AUTHOR, AFFILIATION))
    w(' Official repository : %s      (GNU GPL v3 or later)' % REPOSITORY)
    w(' Based on McMaille 4.00 by %s : %s' % (ORIGINAL_AUTHOR, ORIGINAL_URL))
    w(' Please cite : %s' % CITE_SOFTWARE)
    w('               %s' % CITE_ORIGINAL)
    w(LINE)
    w(' Input file   : %s' % os.path.abspath(inp.path))
    w(' Title        : %s' % inp.title)
    w(' Date         : %s        total time %.1f s%s'
      % (now, elapsed, '   (interrupted by user)' if interrupted else ''))
    w(' Wavelength   : %.5f A        zero point added to the data : %.4f deg'
      % (inp.wavelength, inp.zero))
    mode = {0: 'Monte Carlo', 1: 'grid search', 2: 'Monte Carlo + grid search',
            3: 'black box Monte Carlo'}[inp.ngrid]
    if inp.blackbox and inp.blackbox_grid:
        mode += ' + grid search'
    if inp.blackbox and inp.no_triclinic:
        mode += ' (no triclinic)'
    w(' Mode         : %s (Ngrid %d)' % (mode, inp.ngrid))
    w(' Column width : W = %.4f deg      max. unindexed peaks Nind = %d'
      % (inp.w if inp.w > 0 else -inp.w, inp.nind))
    w(' Rp limits    : Rmin %.4f (stop)   Rmax %.3f (keep)%s   Rmaxref %.3f'
      % (inp.rmin, inp.rmax, ' dynamic' if inp.rmax_dynamic else '',
         inp.rmaxref))
    w(' Engine       : %s, %d thread(s), refinement "%s", reflection lists "%s", seed %s'
      % ('numba' if K.HAVE_NUMBA else 'pure Python (slow)', _nthreads(),
         opts.refine, opts.hkl_source, opts.seed if opts.seed is not None else 'random'))
    if inp.given_as_d:
        w(' NOTE         : peak positions were given as d spacings')
    for msg in inp.warnings:
        w(' WARNING      : %s' % msg)
    w('')
    if auto:
        from .auto import summary_lines
        w(THIN)
        w(' AUTOMATIC PARAMETERS (--auto): this report is pass 2 of 2')
        w(THIN)
        for line in summary_lines(auto):
            w(line)
        if auto.get('auto_dat'):
            w('   The pass-2 input is saved as %s.' % auto['auto_dat'])
        w('   Search time: pass 1 %.1f s, pass 2 %.1f s.'
          % (auto.get('time1', 0.0), auto.get('time2', 0.0)))
        w('')
    if best:
        w(THIN)
        w(' RESULT AT A GLANCE')
        w(THIN)
        for rank, sol in enumerate(best, start=1):
            a = sol.analysis
            s = cell_strings(sol.sysid, a)
            w('  %d. %-12s %s  a=%s b=%s c=%s  al=%s be=%s ga=%s  V=%s'
              % (rank, SYS_NAMES[sol.sysid], sol.centring, s[0], s[1], s[2], s[3], s[4],
                 s[5], fmt_esd(a['volume'], a['volume_esd'], 2)))
            w('     %d/%d peaks indexed, M(%d)=%.1f, F(%d)=%.1f, Score=%.1f'
              % (a['n_indexed'], a['n_peaks'], a['n_fom'], a['m20'], a['n_fom'], a['f20'],
                 a['score']))
        w('')
    w(' OBSERVED PEAKS (%d)' % prob.n)
    w('    #    2theta      d(A)      I(rel)    W')
    imax = max(prob.iobs)
    for j in range(prob.n):
        w('  %3d  %8.4f  %8.4f  %8.2f  %6.3f'
          % (j + 1, prob.tto[j], prob.d[j], 100 * prob.iobs[j] / imax,
             prob.width[j]))
    w('')
    w(THIN)
    w(' SEARCH SUMMARY')
    w(THIN)
    w('  %-34s %5s %10s %8s %9s %6s %8s  %s'
      % ('search', 'runs', 'trials', 'refined', 'time(s)', 'hkl', 'best Rp', 'remark'))
    for r in plan_reports:
        st = r.stage
        name = '%s %s%s' % (SYS_NAMES[st.sysid], st.method.upper(),
                            (' [%s]' % st.label) if st.label else '')
        w('  %-34s %5d %10d %8d %9.1f %6d %8s  %s'
          % (name[:34], r.runs_done, r.trials, r.refined, r.seconds, r.nhkl,
             ('%.4f' % r.best_rp) if r.best_rp < 1 else '-', r.stopped))
    w('  distinct cell proposals kept: %d' % len(store.solutions))
    w('')
    if not ranked:
        w(LINE)
        w(' NO CELL FOUND satisfying the criteria (Rp < Rmax, Rp(indexed) < 0.15,')
        w(' at most Nind unindexed peaks).  Suggestions: enlarge the parameter or volume')
        w(' limits, increase the number of tests, increase W or Nind, check the zero point')
        w(' and the peak positions.')
        w(LINE)
        _write(path, L)
        return
    # ---- best solutions in detail ----
    for rank, sol in enumerate(best if best else ranked[:1], start=1):
        a = sol.analysis
        s = cell_strings(sol.sysid, a)
        w(LINE)
        title = 'BEST SOLUTION' if rank == 1 else 'SOLUTION %d' % rank
        w(' %s  (rank %d)' % (title, rank))
        w(LINE)
        w('  crystal system : %-13s lattice : %s      holohedral space group : %s (No. %d)'
          % (SYS_NAMES[sol.sysid], sol.centring, a['sg_name'], a['sg_number']))
        if a.get('supercell_of'):
            j, n = a['supercell_of']
            w('  NOTE: supercell (volume x%d) of the cell ranked #%d -- all its lines are' % (n, j))
            w('        predicted by that smaller cell as well.')
        w('  a = %-14s b = %-14s c = %-14s A' % (s[0], s[1], s[2]))
        w('  alpha = %-10s beta = %-10s gamma = %-10s deg     V = %s A^3'
          % (s[3], s[4], s[5], fmt_esd(a['volume'], a['volume_esd'], 3)))
        if a['zero_refined']:
            w('  zero shift (refined, added to 2theta) : %s deg'
              % fmt_esd(a['zero'], a['zero_esd'], 4))
        else:
            w('  zero shift : not refined')
        w('  indexed peaks : %d / %d  (tolerance W/6)   %d / %d with the full column width'
          % (a['n_indexed'], a['n_peaks'], a['n_indexed_wide'], a['n_peaks']))
        w('  M(%d) = %.1f    F(%d) = %.1f (%.4f, %d)    Rp = %.4f    Score = %.2f'
          '    found %d time(s)'
          % (a['n_fom'], a['m20'], a['n_fom'], a['f20'], a['eps_tt'], a['ncalc'],
             a['rp_best'], a['score'], sol.nsol))
        w('  rms 2theta residual : %.4f deg     found by: %s'
          % (a['sigma_tt'], sol.stage))
        w('')
        for line in uncertainty_lines(sol.sysid, a, inp.wavelength,
                                      getattr(opts, 'wavelength_esd', 0.0)):
            w(line)
        w('')
        w('     #   h   k   l    2th(obs)  2th(calc)    delta     d(obs)    d(calc)   I(rel)  note')
        for r in a['rows']:
            if 'hkl' in r:
                note = ''
                if not r['indexed']:
                    note = 'NOT INDEXED (nearest line shown)'
                elif r['alternatives']:
                    alts = ', '.join('(%s)' % ' '.join(str(x) for x in h)
                                     for h in r['alternatives'][:2])
                    note = 'also ' + alts + (' ...' if len(r['alternatives']) > 2 else '')
                w('  %4d %s  %9.4f  %9.4f  %8.4f  %9.4f  %9.4f  %7.1f  %s'
                  % (r['i'], _hkl_str(r['hkl']), r['tt_corr'], r['tt_calc'],
                     r['delta'], r['d_obs'], r['d_calc'],
                     100 * r['intensity'] / imax, note))
            else:
                w('  %4d   -   -   -  %9.4f                        %9.4f             %7.1f  NOT INDEXED'
                  % (r['i'], r['tt_corr'], r['d_obs'], 100 * r['intensity'] / imax))
        w('')
    # ---- ranked list ----
    w(LINE)
    w(' RANKED LIST OF CELL PROPOSALS (best %d of %d)' % (min(20, len(ranked)), len(ranked)))
    w(' Lattices are sorted by their best Score.  Equivalent descriptions -- the same lattice')
    w(' in another crystal system, or another lattice predicting the same line positions --')
    w(' follow the preferred one (highest symmetry, then smallest volume, among those that')
    w(' fit as well) and are marked "equivalent to #k".')
    w(LINE)
    w('  # system       L      a         b         c        alpha    beta    gamma       V      '
      ' Rp   Ind   M(N)    F(N)   Score Nsol  note')
    for i, sol in enumerate(ranked[:20], start=1):
        a = sol.analysis
        c = a['cell']
        note = ''
        if a.get('same_as'):
            note = 'equivalent to #%d' % a['same_as']
        else:
            if a.get('supercell_of'):
                note += ('; ' if note else '') + 'supercell (x%d) of #%d' % (
                    a['supercell_of'][1], a['supercell_of'][0])
        w(' %2d %-12s %s %9.4f %9.4f %9.4f %8.3f %8.3f %8.3f %9.2f %6.3f %2d/%-2d %6.1f %7.1f %7.2f %4d  %s'
          % (i, SYS_NAMES[sol.sysid], sol.centring, c[0], c[1], c[2], c[3], c[4],
             c[5], a['volume'], a['rp_best'], a['n_indexed'], a['n_peaks'],
             a['m20'], a['f20'], a['score'], sol.nsol, note))
    w('')
    w('  Rp    : McMaille profile factor with the full column width W, on all peaks (best of')
    w('          the Monte Carlo refinement and of the final least squares)')
    w('  Ind   : peaks indexed within W/6;  M(N), F(N): de Wolff and Smith-Snyder figures of')
    w('          merit on the first N<=20 indexed lines (distinct lines, lattice absences)')
    w('  Score : 100/(Rp*N20) x symmetry factor (6 cubic/rhombohedral, 4 hexagonal/tetragonal,')
    w('          2 orthorhombic, 1 mono/triclinic), N20 = distinct lines of the lattice (with')
    w('          its centring absences) up to the 20th indexed peak.  It is McMaille\'s McM20')
    w('          with exact lattice absences; the original McM20 is given in the CSV file.')
    w('')
    # ---- by crystal system ----
    w(THIN)
    w(' BEST CELL OF EACH CRYSTAL SYSTEM')
    w(THIN)
    seen = set()
    for sol in ranked:
        if sol.sysid in seen:
            continue
        seen.add(sol.sysid)
        a = sol.analysis
        c = a['cell']
        w('  %-12s %s  a=%8.4f b=%8.4f c=%8.4f  al=%7.3f be=%7.3f ga=%7.3f  V=%9.2f'
          '  Rp=%.3f  M=%.1f  Score=%.2f'
          % (SYS_NAMES[sol.sysid], sol.centring, c[0], c[1], c[2], c[3], c[4],
             c[5], a['volume'], a['rp_best'], a['m20'], a['score']))
    w('')
    if two_phase:
        w(THIN)
        w(' TWO-PHASE MODE (Rmax > 0.5): pairs of cells explaining most peaks')
        w(THIN)
        for (s1, s2, nexp) in two_phase[:30]:
            for s in (s1, s2):
                c = s.analysis['cell'] if s.analysis else s.cell
                w('  %-12s %s  a=%8.4f b=%8.4f c=%8.4f  al=%7.3f be=%7.3f ga=%7.3f  Rp2=%.3f'
                  % (SYS_NAMES[s.sysid], s.centring, *c, s.rp2))
            w('      -> %d peaks explained together' % nexp)
        w('')
    if inp.verbose:
        w(THIN)
        w(' ALL CELL PROPOSALS IN THE ORDER FOUND (verbose mode: negative wavelength)')
        w(THIN)
        w('     t(s)  system        Rp     Rp2  Ind  Nsol  cell as found by the search')
        for sol in sorted(store.solutions, key=lambda s: s.found_at)[:5000]:
            c = C.params_to_cell(sol.raw_sysid, sol.raw_params)
            w('  %7.1f  %-12s %6.3f %6.3f %3d %5d  %8.4f %8.4f %8.4f %7.3f %7.3f %7.3f'
              % (sol.found_at, SYS_NAMES[sol.raw_sysid], sol.rp, sol.rp2, sol.nind,
                 sol.nsol, *c))
        w('')
    w(LINE)
    top = best[0] if best else ranked[0]
    a = top.analysis
    w(' SUGGESTED CELL: %s %s, a=%.4f b=%.4f c=%.4f alpha=%.3f beta=%.3f gamma=%.3f, V=%.2f'
      % (SYS_NAMES[top.sysid], top.centring, *a['cell'], a['volume']))
    w(' As recommended for McMaille, check the highest-symmetry / smallest-volume cells with')
    w(' a high figure of merit that index all lines, then confirm by whole-pattern fitting')
    w(' (Le Bail or Pawley), starting from the holohedral space group of the lattice.')
    w(LINE)
    w(' Report written by %s, developed by %s - %s' % (FULL_NAME, AUTHOR, REPOSITORY))
    w(' Based on McMaille 4.00 by %s - %s' % (ORIGINAL_AUTHOR, ORIGINAL_URL))
    w(LINE)
    _write(path, L)


def _write(path, lines):
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(lines) + '\n')


def _nthreads():
    if K.HAVE_NUMBA:
        import numba
        return numba.get_num_threads()
    return 1


# ---------------------------------------------------------------------------
#  CSV / CHEKCELL / black box -new.dat
# ---------------------------------------------------------------------------
def write_csv(path, ranked):
    with open(path, 'w', newline='') as f:
        wr = csv.writer(f)
        wr.writerow(['rank', 'system', 'lattice', 'a', 'b', 'c', 'alpha', 'beta',
                     'gamma', 'volume', 'esd_a', 'esd_b', 'esd_c', 'esd_alpha',
                     'esd_beta', 'esd_gamma', 'zero_shift', 'Rp', 'Rp_search',
                     'Rp2_indexed', 'n_indexed', 'n_peaks', 'M_N', 'F_N', 'N',
                     'Score', 'McM20_original', 'Nsol', 'found_by',
                     'esd_volume', 'esd_zero', 'n_lsq', 'n_param', 'dof',
                     'sigma_2theta', 't95'])
        for i, s in enumerate(ranked, start=1):
            a = s.analysis
            wr.writerow([i, SYS_NAMES[s.sysid], s.centring] +
                        ['%.5f' % x for x in a['cell']] + ['%.3f' % a['volume']] +
                        ['%.5f' % x for x in a['esd']] +
                        ['%.4f' % a['zero'], '%.4f' % a['rp'], '%.4f' % s.rp,
                         '%.4f' % a['rp2'], a['n_indexed'], a['n_peaks'],
                         '%.2f' % a['m20'], '%.2f' % a['f20'], a['n_fom'],
                         '%.3f' % a['score'], '%.3f' % a['mcm20'], s.nsol, s.stage,
                         '%.4f' % a['volume_esd'], '%.5f' % a['zero_esd'],
                         a.get('nref', 0), a.get('nparam', 0), a.get('dof', 0),
                         '%.5f' % a['sigma_tt'], '%.3f' % a.get('t95', float('nan'))])


def write_ckm(path, ranked, limit=20):
    """Cell list in the CHEKCELL format used by McMaille."""
    lines = []
    if not ranked:
        _write(path, lines)
        return
    v1 = ranked[0].analysis['volume']
    for s in ranked[:limit]:
        a = s.analysis
        lines.append('%2d%8.2f%11.3f%6.2f%39s%9.4f%9.4f%9.4f%8.3f%8.3f%8.3f'
                     % (min(a['n_indexed'], 99), min(a['score'], 99999.99),
                        a['volume'], a['volume'] / v1, '', *a['cell']))
    _write(path, lines)


def write_new_dat(path, inp, prob):
    """Black box mode: control file for a further manual run (cubic)."""
    L = ['! written by ' + CREDIT_LINE, inp.title, '! Wavelength, zeropoint, Ngrid',
         '%9.6f  %7.4f 0' % (inp.wavelength, inp.zero),
         '! Codes for symmetry', '1 0 0 0 0 0', '! W, Nind',
         '%5.3f%3d' % (inp.w, inp.nind),
         '!Pmin, Pmax, Vmin, Vmax, Rmin, Rmax, Rmaxref',
         ' 2. 50. 8. 125000. 0.05 0.15 0.50', '! Ntests, Nruns', '-100 20',
         '!  2-theta   Intensity']
    for t, i in zip(prob.tto - inp.zero, prob.iobs):
        L.append('%10.4f %10.3f' % (t, i))
    _write(path, L)
