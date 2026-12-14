# SPDX-License-Identifier: GPL-3.0-or-later
#
# McMaille-Py -- powder pattern indexing by Monte Carlo and grid search.
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 McMaille-Py contributors (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Output files: readable report, CIF files of the best cells, CSV table of
all proposals, CHEKCELL .ckm list and the black-box -new.dat file."""
import csv
import datetime
import math
import os

from . import __version__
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
    """Which of the 6 cell parameters are free (True) for the CIF esd."""
    if sysid == K.CUBIC:
        return [True, False, False, False, False, False]
    if sysid in (K.HEXAGONAL, K.RHOMBOHEDRAL, K.TETRAGONAL):
        return [True, False, True, False, False, False]
    if sysid == K.ORTHORHOMBIC:
        return [True, True, True, False, False, False]
    if sysid == K.MONOCLINIC:
        return [True, True, True, False, True, False]
    return [True] * 6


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
def write_report(path, inp, prob, opts, plan_reports, ranked, best, cif_files,
                 elapsed, log, interrupted, store, two_phase=None):
    now = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    L = []
    w = L.append
    w(LINE)
    w(' McMaille-Py %s  --  powder pattern indexing by Monte Carlo and grid search'
      % __version__)
    w(' Python port of McMaille 4.00 by A. Le Bail (2002-2006)   |   GNU GPL v3 or later')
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
            w('     %d/%d peaks indexed, M(%d)=%.1f, F(%d)=%.1f, Score=%.1f   -> %s'
              % (a['n_indexed'], a['n_peaks'], a['n_fom'], a['m20'], a['n_fom'], a['f20'],
                 a['score'], os.path.basename(cif_files[rank - 1]) if rank <= len(cif_files) else '-'))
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
        w(' %s  (rank %d)%s' % (title, rank,
                                ('   ->  %s' % os.path.basename(cif_files[rank - 1]))
                                if rank <= len(cif_files) else ''))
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
            if any(sol is b for b in best):
                note = 'CIF %d' % ([id(b) for b in best].index(id(sol)) + 1)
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
    w(' (Le Bail or Pawley).  The CIF files contain the refined cells, the lattice, the')
    w(' holohedral space group (all lattice reflections allowed) and the indexed peaks.')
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
#  CIF
# ---------------------------------------------------------------------------
def _cif_text(s):
    s = s.replace('\n', ' ').strip()
    if not s:
        return "'?'"
    if "'" not in s:
        return "'%s'" % s
    if '"' not in s:
        return '"%s"' % s
    return '\n;\n%s\n;' % s


def write_cif(path, name, rank, inp, prob, sol, opts):
    a = sol.analysis
    s = cell_strings(sol.sysid, a)
    block = ''.join(ch if ch.isalnum() or ch in '_-' else '_' for ch in name)
    now = datetime.datetime.now()
    rows = a['rows']
    idx_rows = [r for r in rows if r['indexed']]
    L = []
    w = L.append
    w('#\\#CIF_1.1')
    w('#' + '=' * 78)
    w('# Unit cell from powder indexing - McMaille-Py %s (rank %d)' % (__version__, rank))
    w('# Input file: %s' % os.path.basename(inp.path))
    w('# Indexing gives the lattice only: there are no atomic positions here.')
    w('# The space group is the holohedry of the lattice (no extinction other')
    w('# than the lattice centring), suitable for Le Bail / Pawley fitting.')
    w('#' + '=' * 78)
    w('')
    w('data_%s_rank%d' % (block, rank))
    w('')
    w('_audit_creation_date              %s' % now.strftime('%Y-%m-%d'))
    w('_audit_creation_method            %s'
      % _cif_text('McMaille-Py %s, Python port of McMaille 4.00 (A. Le Bail)' % __version__))
    w('_computing_cell_refinement        %s'
      % _cif_text('McMaille-Py: least squares on 2theta, %s'
                  % ('zero shift refined' if a['zero_refined'] else 'zero shift fixed')))
    w('_computing_structure_solution     %s'
      % _cif_text('McMaille-Py indexing (Monte Carlo / grid search)'))
    w('_chemical_name_common             %s' % _cif_text(inp.title or '?'))
    w('')
    w('_diffrn_radiation_wavelength      %.6f' % inp.wavelength)
    w('_cell_measurement_reflns_used     %d' % a['n_indexed'])
    th = [r['tt_corr'] / 2 for r in idx_rows] or [0.0]
    w('_cell_measurement_theta_min       %.4f' % min(th))
    w('_cell_measurement_theta_max       %.4f' % max(th))
    w('')
    w('_space_group_crystal_system       %s'
      % ('trigonal' if sol.sysid == K.RHOMBOHEDRAL else SYS_NAMES[sol.sysid]))
    w('_space_group_name_H-M_alt         %s' % _cif_text(a['sg_name']))
    w('_space_group_IT_number            %d' % a['sg_number'])
    w('_symmetry_cell_setting            %s'
      % ('rhombohedral' if sol.sysid == K.RHOMBOHEDRAL else SYS_NAMES[sol.sysid]))
    w('_symmetry_space_group_name_H-M    %s' % _cif_text(a['sg_name'].replace(' :H', '')))
    w('_symmetry_Int_Tables_number       %d' % a['sg_number'])
    w('')
    w('loop_')
    w('_space_group_symop_id')
    w('_space_group_symop_operation_xyz')
    for i, op in enumerate(a['symops'], start=1):
        w('%3d  %s' % (i, op))
    w('')
    w('_cell_length_a                    %s' % s[0])
    w('_cell_length_b                    %s' % s[1])
    w('_cell_length_c                    %s' % s[2])
    w('_cell_angle_alpha                 %s' % s[3])
    w('_cell_angle_beta                  %s' % s[4])
    w('_cell_angle_gamma                 %s' % s[5])
    w('_cell_volume                      %s' % fmt_esd(a['volume'], a['volume_esd'], 3))
    w('_cell_formula_units_Z             ?')
    w('')
    det = ('Indexing figures of merit (first %d indexed lines):\n'
           '  M(%d) = %.2f (de Wolff), F(%d) = %.2f (%.4f, %d) (Smith & Snyder)\n'
           '  McMaille Rp = %.4f, Score = %.2f, peaks indexed %d of %d\n'
           '  zero shift added to 2theta = %s deg%s\n'
           '  rms 2theta residual = %.4f deg; cell found %d time(s); %s'
           % (a['n_fom'], a['n_fom'], a['m20'], a['n_fom'], a['f20'], a['eps_tt'],
              a['ncalc'], a['rp_best'], a['score'], a['n_indexed'], a['n_peaks'],
              fmt_esd(a['zero'], a['zero_esd'], 4),
              '' if a['zero_refined'] else ' (not refined)',
              a['sigma_tt'], sol.nsol, sol.stage))
    w('_refine_special_details')
    w(';')
    for ln in det.split('\n'):
        w(ln)
    w(';')
    w('')
    w('# Observed peak list (2theta corrected by the zero shift)')
    w('loop_')
    w('_pd_peak_id')
    w('_pd_peak_2theta_centroid')
    w('_pd_peak_d_spacing')
    w('_pd_peak_intensity')
    w('_pd_peak_width_2theta')
    for r in rows:
        w('%4d %10.4f %10.5f %10.3f %7.4f'
          % (r['i'], r['tt_corr'], r['d_obs'], r['intensity'], prob.width[r['i'] - 1]))
    w('')
    w('# Indexed reflections (calculated d spacing and 2theta)')
    w('loop_')
    w('_refln_index_h')
    w('_refln_index_k')
    w('_refln_index_l')
    w('_refln_d_spacing')
    w('_pd_refln_peak_id')
    for r in idx_rows:
        h = r['hkl']
        w('%4d %4d %4d %10.5f %4d' % (h[0], h[1], h[2], r['d_calc'], r['i']))
    w('')
    w('#END of data_%s_rank%d' % (block, rank))
    _write(path, L)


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
                     'Score', 'McM20_original', 'Nsol', 'found_by'])
        for i, s in enumerate(ranked, start=1):
            a = s.analysis
            wr.writerow([i, SYS_NAMES[s.sysid], s.centring] +
                        ['%.5f' % x for x in a['cell']] + ['%.3f' % a['volume']] +
                        ['%.5f' % x for x in a['esd']] +
                        ['%.4f' % a['zero'], '%.4f' % a['rp'], '%.4f' % s.rp,
                         '%.4f' % a['rp2'], a['n_indexed'], a['n_peaks'],
                         '%.2f' % a['m20'], '%.2f' % a['f20'], a['n_fom'],
                         '%.3f' % a['score'], '%.3f' % a['mcm20'], s.nsol, s.stage])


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
    L = [inp.title, '! Wavelength, zeropoint, Ngrid',
         '%9.6f  %7.4f 0' % (inp.wavelength, inp.zero),
         '! Codes for symmetry', '1 0 0 0 0 0', '! W, Nind',
         '%5.3f%3d' % (inp.w, inp.nind),
         '!Pmin, Pmax, Vmin, Vmax, Rmin, Rmax, Rmaxref',
         ' 2. 50. 8. 125000. 0.05 0.15 0.50', '! Ntests, Nruns', '-100 20',
         '!  2-theta   Intensity']
    for t, i in zip(prob.tto - inp.zero, prob.iobs):
        L.append('%10.4f %10.3f' % (t, i))
    _write(path, L)
