# SPDX-License-Identifier: GPL-3.0-or-later
#
# McMaille-Py -- powder pattern indexing by Monte Carlo and grid search.
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 McMaille-Py contributors (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Command line interface:  ``mcmaille name``  (reads name.dat)."""
import argparse
import os
import sys
import time

import numpy as np

from . import __version__
from . import analysis as A
from . import inputfile
from . import kernels as K
from . import output as O
from . import search as S

BANNER = """\
==============================================================================
 McMaille-Py %s - powder pattern indexing by Monte Carlo and grid search
 Python port of McMaille 4.00 (A. Le Bail).  GNU GPL v3 or later.
 If useful, please cite: A. Le Bail, Powder Diffraction 19 (2004) 249-254.
==============================================================================""" % __version__


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog='mcmaille',
        description='Index a powder diffraction pattern (McMaille .dat input).',
        epilog='Outputs: NAME_report.txt, NAME_best1..3.cif, NAME_cells.csv, '
               'NAME.ckm (and NAME-new.dat in black box mode).')
    p.add_argument('name', nargs='?', help='input file (NAME or NAME.dat)')
    p.add_argument('-o', '--outdir', help='output directory (default: next to the input)')
    p.add_argument('-t', '--threads', type=int, default=0,
                   help='number of threads (default: all cores)')
    p.add_argument('--chains', type=int, default=0,
                   help='parallel Monte Carlo chains (default: 4 per thread)')
    p.add_argument('--seed', type=int, default=None,
                   help='random seed (reproducible runs for a given thread count)')
    p.add_argument('--refine', choices=['lsq', 'mc'], default='lsq',
                   help='local refinement of promising cells: lsq = least squares '
                        'on the metric + short polish (default, fast); mc = '
                        'original McMaille Monte Carlo refinement')
    p.add_argument('--refine-margin', type=int, default=None,
                   help='also refine proposals that index up to M peaks fewer than '
                        'N-Nind (default with --refine lsq: 1 cubic/hexagonal/'
                        'tetragonal, 2 orthorhombic, 3 monoclinic, 5 triclinic; '
                        '0 with --refine mc)')
    p.add_argument('--hkl', choices=['box', 'files'], default='box',
                   help='reflection lists: box = generated for the search box '
                        '(default); files = the original cub/hex/rho/tet/ort/'
                        'mon/tri.hkl lists')
    p.add_argument('--hkl-dir', help='directory with the .hkl files (with --hkl files)')
    p.add_argument('--nsol-stop', type=int, default=5,
                   help='stop a run when the same cell was found more than N '
                        'times (McMaille behaviour, default 5; 0 = never)')
    p.add_argument('--top', type=int, default=3,
                   help='number of best cells written as CIF files (default 3)')
    p.add_argument('--no-zero', action='store_true',
                   help='do not refine a zero shift in the final refinement')
    p.add_argument('--time-limit', type=float, default=0.0,
                   help='stop the searches after this many seconds and report')
    p.add_argument('-q', '--quiet', action='store_true', help='less screen output')
    p.add_argument('-V', '--version', action='version', version='%(prog)s ' + __version__)
    return p.parse_args(argv)


def _resolve_input(name):
    if name is None:
        try:
            name = input('  Entry file (no extension) ?? ').strip()
        except EOFError:
            name = ''
    if not name:
        sys.exit('No input file given.')
    cands = [name, name + '.dat'] if not name.lower().endswith('.dat') else [name]
    for c in cands:
        if os.path.isfile(c):
            return c
    sys.exit('That file does not exist: %s' % name)


def two_phase_pairs(prob, ranked):
    """Two-phase mode: pairs of cells that explain most peaks together."""
    info = []
    for s in ranked:
        a = s.analysis
        if a['rp2'] > 0.30:
            continue
        mask = np.array([r['indexed'] for r in a['rows']])
        info.append((s, mask))
    pairs = []
    for i in range(len(info)):
        for j in range(i + 1, len(info)):
            s1, m1 = info[i]
            s2, m2 = info[j]
            if s1.analysis['rp2'] + s2.analysis['rp2'] > 0.40:
                continue
            n = int(np.sum(m1 | m2))
            if n >= prob.n - 10:
                pairs.append((s1, s2, n))
    pairs.sort(key=lambda t: -t[2])
    return pairs


def main(argv=None):
    args = parse_args(argv)
    path = _resolve_input(args.name)
    if args.threads and K.HAVE_NUMBA:
        import numba
        numba.set_num_threads(min(args.threads, numba.config.NUMBA_NUM_THREADS))
    if not args.quiet:
        print(BANNER)
        if not K.HAVE_NUMBA:
            print(' WARNING: numba is not installed - running in pure Python, '
                  'which is extremely slow.\n          Install it with: '
                  'pip install numba')
    try:
        inp = inputfile.read_input(path)
    except inputfile.InputError as e:
        sys.exit('Error in %s: %s' % (path, e))
    base = os.path.splitext(os.path.basename(path))[0]
    outdir = args.outdir or os.path.dirname(os.path.abspath(path))
    os.makedirs(outdir, exist_ok=True)
    stem = os.path.join(outdir, base)

    opts = S.Options(threads=args.threads, chains=args.chains, seed=args.seed,
                     refine=args.refine, hkl_source=args.hkl,
                     hkl_dir=args.hkl_dir, nsol_stop=args.nsol_stop,
                     time_limit=args.time_limit, quiet=args.quiet,
                     refine_margin=args.refine_margin)
    prob = S.Problem(inp)
    store = S.SolutionStore(prob)
    store.characterizer = lambda sysid, p: A.characterize(prob, sysid, p)
    log = []
    if not args.quiet:
        print(' Data file : %s   (%d peaks, wavelength %.5f A)'
              % (path, prob.n, inp.wavelength))
        print(' dmax = %.4f A   -  be sure that the parameter limits allow all '
              'possibilities.' % prob.d[0])
        if prob.d[0] + 0.04 > 30:
            print(' WARNING: dmax > 30 A. Divide the wavelength by 10, and multiply '
                  'the cell parameters by 10.')
        for w in inp.warnings:
            print(' WARNING: %s' % w)
        print(' Press Ctrl-C at any time to stop and save the results.')
    if K.HAVE_NUMBA and not args.quiet:
        print(' Compiling kernels (first run only, cached afterwards)...', flush=True)
    t0 = time.time()
    stages = S.build_plan(inp, prob)
    if not stages:
        sys.exit('Nothing to do: no crystal system selected.')
    searcher = S.Searcher(inp, prob, store, opts, log)
    searcher.run(stages)

    if not args.quiet:
        print('\n Analysing %d cell proposal(s)...' % len(store.solutions), flush=True)
    ranked = A.analyse_all(prob, store, refine_zero=not args.no_zero)
    cif_files = []
    best = A.select_distinct(ranked, max(0, args.top))
    for rank, sol in enumerate(best, start=1):
        fn = '%s_best%d.cif' % (stem, rank)
        O.write_cif(fn, base, rank, inp, prob, sol, opts)
        cif_files.append(fn)
    two = two_phase_pairs(prob, ranked) if inp.rmax > 0.5 else None
    elapsed = time.time() - t0
    report = stem + '_report.txt'
    O.write_report(report, inp, prob, opts, searcher.reports, ranked, best,
                   cif_files, elapsed, log, searcher.interrupted, store, two)
    O.write_csv(stem + '_cells.csv', ranked)
    O.write_ckm(stem + '.ckm', ranked)
    if inp.blackbox:
        O.write_new_dat(stem + '-new.dat', inp, prob)

    if not args.quiet:
        print()
        if ranked:
            print(' Best cells:')
            print('   #  system        L        a         b         c      alpha    beta   gamma'
                  '        V     Rp    Ind    M(N)  Score')
            for i, s in enumerate(ranked[:5], start=1):
                a = s.analysis
                print('  %2d  %-12s  %s  %9.4f %9.4f %9.4f %7.3f %7.3f %7.3f %9.2f %6.3f %2d/%-2d %7.1f %6.1f'
                      % (i, O.SYS_NAMES[s.sysid], s.centring, *a['cell'], a['volume'],
                         a['rp_best'], a['n_indexed'], a['n_peaks'], a['m20'], a['score']))
        else:
            print(' No cell found - see the report for suggestions.')
        print()
        print(' Report : %s' % report)
        for fn in cif_files:
            print(' CIF    : %s' % fn)
        print(' Total time: %.1f s' % elapsed)
    return 0


if __name__ == '__main__':
    sys.exit(main())
