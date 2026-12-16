# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Command line interface:  ``mcmaille name``  (reads name.dat)."""
import argparse
from dataclasses import dataclass
import os
import sys
import time
from typing import List, Optional

import numpy as np

from . import AUTHOR, CITE_SOFTWARE, FULL_NAME, ORIGINAL_URL, REPOSITORY
from . import analysis as A
from . import inputfile
from . import kernels as K
from . import output as O
from . import search as S

BANNER = """\
==============================================================================
 %(full)s - powder pattern indexing by Monte Carlo and grid search
 Developed by %(author)s, LENS - European Laboratory for Non-Linear Spectroscopy
 %(repo)s          GNU GPL v3 or later
 Based on McMaille 4.00 by Armel Le Bail
 (%(orig)s)
 Please cite: %(cite_sw)s
              A. Le Bail, Powder Diffraction 19 (2004) 249-254
==============================================================================""" % dict(
    full=FULL_NAME, author=AUTHOR, repo=REPOSITORY, orig=ORIGINAL_URL, cite_sw=CITE_SOFTWARE)


class _VersionAction(argparse.Action):
    """--version: print the credit lines unchanged (argparse would re-wrap them)."""

    def __init__(self, option_strings, dest=argparse.SUPPRESS, default=argparse.SUPPRESS,
                 help=None):
        super().__init__(option_strings, dest=dest, default=default, nargs=0, help=help)

    def __call__(self, parser, namespace, values, option_string=None):
        print('%s by %s\n%s\nBased on McMaille 4.00 by Armel Le Bail, %s'
              % (FULL_NAME, AUTHOR, REPOSITORY, ORIGINAL_URL))
        parser.exit()


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog='mcmaille',
        description='%s by %s: index a powder diffraction pattern (McMaille '
                    '.dat input).  %s' % (FULL_NAME, AUTHOR, REPOSITORY),
        epilog='Outputs: NAME_report.txt, NAME_cells.csv, NAME.ckm (and '
               'NAME-new.dat in black box mode).  At the end a window shows '
               'the pattern and the cells found (use --no-gui to skip it).  '
               'Please cite: %s; A. Le Bail, Powder Diffraction 19 (2004) 249-254.'
               % CITE_SOFTWARE)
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
                   help='number of best cells detailed in the report (default 3)')
    p.add_argument('--wavelength-esd', type=float, default=0.0, metavar='DL',
                   help='uncertainty of the wavelength (A); its systematic effect on '
                        'the cell lengths and the volume is added in the report')
    p.add_argument('--no-zero', action='store_true',
                   help='do not refine a zero shift in the final refinement')
    p.add_argument('--time-limit', type=float, default=0.0,
                   help='stop the searches after this many seconds and report')
    p.add_argument('--auto', action='store_true',
                   help='two-pass search: pass 1 with the input parameters (Rmin = -1, '
                        'Rmax >= 0.35), then W, Nind and Rmax derived from the precision '
                        'of the peak positions measured on the best cell, and pass 2 '
                        '(see README, "Automatic choice")')
    p.add_argument('--no-gui', action='store_true',
                   help='do not open the results window at the end')
    p.add_argument('-q', '--quiet', action='store_true', help='less screen output')
    p.add_argument('-V', '--version', action=_VersionAction,
                   help="show the program's version, author and repository, and exit")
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


@dataclass
class JobResult:
    inp: inputfile.McMailleInput
    opts: S.Options
    prob: S.Problem
    store: S.SolutionStore
    searcher: S.Searcher
    ranked: list
    best: list
    elapsed: float
    files: List[str]


def run_job(inp, opts, refine_zero=True, top=3, on_message=None,
            searcher_box: Optional[list] = None):
    """Search + analysis for one input.  `searcher_box`, if given, receives
    the Searcher before the search starts (so that it can be stopped)."""
    t0 = time.time()
    prob = S.Problem(inp)
    store = S.SolutionStore(prob)
    store.characterizer = lambda sysid, p: A.characterize(prob, sysid, p)
    stages = S.build_plan(inp, prob)
    searcher = S.Searcher(inp, prob, store, opts, [], on_message=on_message)
    if searcher_box is not None:
        searcher_box.append(searcher)
    if stages:
        searcher.run(stages)
    if on_message:
        on_message('progress', 'analysing %d cell proposal(s)...' % len(store.solutions))
    ranked = A.analyse_all(prob, store, refine_zero=refine_zero)
    best = A.select_distinct(ranked, max(1, top))
    return JobResult(inp, opts, prob, store, searcher, ranked, best,
                     time.time() - t0, [])


def write_outputs(res, stem, auto=None):
    inp, prob = res.inp, res.prob
    two = two_phase_pairs(prob, res.ranked) if inp.rmax > 0.5 else None
    report = stem + '_report.txt'
    O.write_report(report, inp, prob, res.opts, res.searcher.reports, res.ranked,
                   res.best, res.elapsed, res.searcher.log,
                   res.searcher.interrupted, res.store, two, auto=auto)
    O.write_csv(stem + '_cells.csv', res.ranked)
    O.write_ckm(stem + '.ckm', res.ranked)
    res.files = [report, stem + '_cells.csv', stem + '.ckm']
    if inp.blackbox:
        O.write_new_dat(stem + '-new.dat', inp, prob)
        res.files.append(stem + '-new.dat')
    return res.files


def print_summary(res):
    print()
    if res.ranked:
        print(' Best cells:')
        print('   #  system        L        a         b         c      alpha    beta   gamma'
              '        V     Rp    Ind    M(N)  Score')
        for i, s in enumerate(res.ranked[:5], start=1):
            a = s.analysis
            print('  %2d  %-12s  %s  %9.4f %9.4f %9.4f %7.3f %7.3f %7.3f %9.2f %6.3f %2d/%-2d %7.1f %6.1f'
                  % (i, O.SYS_NAMES[s.sysid], s.centring, *a['cell'], a['volume'],
                     a['rp_best'], a['n_indexed'], a['n_peaks'], a['m20'], a['score']))
    else:
        print(' No cell found - see the report for suggestions.')
    print()
    for fn in res.files:
        print(' Output : %s' % fn)
    print(' Total time: %.1f s' % res.elapsed)


def run_auto(inp, opts, stem, args):
    """--auto: pass 1 with the input parameters, calibration, pass 2."""
    import dataclasses
    from . import auto as AU
    say = (lambda *a: None) if args.quiet else print
    if inp.rmax > 0.5:
        sys.exit('--auto cannot be used in the two-phase mode (Rmax > 0.5).')
    rz = not args.no_zero
    inp1 = AU.first_pass_input(inp)
    say('\n AUTO MODE - pass 1 of 2: input parameters with Rmin = -1, Rmax = %.2f'
        % inp1.rmax)
    res1 = run_job(inp1, opts, refine_zero=rz, top=args.top)
    write_outputs(res1, stem + '_pass1')
    best1 = res1.ranked[0] if res1.ranked else None
    meas = AU.measure(res1.prob, best1) if best1 is not None else None
    if meas is None:
        say('\n AUTO MODE: no usable cell in pass 1, so the parameters cannot be '
            'calibrated.\n The results of pass 1 are reported; see the README for '
            'choosing W, Nind and Rmax by hand.')
        write_outputs(res1, stem)
        if not args.quiet:
            print_summary(res1)
        return res1
    inp2, info = AU.second_pass_input(inp, res1.prob, meas)
    info.update(rmax1=inp1.rmax, best1=AU.cell_line(best1),
                pass1_report=os.path.basename(stem + '_pass1_report.txt'),
                time1=res1.elapsed)
    info['best2'] = '(pass 2 running)'
    info['consistent'] = True
    say('\n AUTO MODE - calibration on the best cell of pass 1:')
    for line in AU.summary_lines(info)[:10]:
        say(line)
    say('\n AUTO MODE - pass 2 of 2')
    opts2 = dataclasses.replace(opts, seed=None if opts.seed is None else opts.seed + 1)
    res2 = run_job(inp2, opts2, refine_zero=rz, top=args.top)
    best2 = res2.ranked[0] if res2.ranked else None
    info.update(best2=AU.cell_line(best2), consistent=AU.same_lattice(best1, best2),
                time2=res2.elapsed)
    if not inp.blackbox:
        newdat = stem + '-auto.dat'
        inputfile.write_input(newdat, inp2, include=range(len(inp.tth)))
        info['auto_dat'] = os.path.basename(newdat)
    write_outputs(res2, stem, auto=info)
    if 'auto_dat' in info:
        res2.files.append(stem + '-auto.dat')
    res2.files += res1.files
    if not args.quiet:
        print_summary(res2)
        print(' AUTO MODE: ' + ('both passes give the same lattice' if info['consistent']
                                else 'WARNING - the two passes give different cells; '
                                     'compare the two reports')
              + ' (pass 1 %.1f s, pass 2 %.1f s).' % (res1.elapsed, res2.elapsed))
    return res2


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
                     refine_margin=args.refine_margin,
                     wavelength_esd=abs(args.wavelength_esd))
    if not args.quiet:
        d0 = inp.wavelength / (2 * np.sin(np.radians(inp.tth[0] / 2)))
        print(' Data file : %s   (%d peaks, wavelength %.5f A)'
              % (path, len(inp.tth), inp.wavelength))
        print(' dmax = %.4f A   -  be sure that the parameter limits allow all '
              'possibilities.' % d0)
        if d0 + 0.04 > 30:
            print(' WARNING: dmax > 30 A. Divide the wavelength by 10, and multiply '
                  'the cell parameters by 10.')
        for w in inp.warnings:
            print(' WARNING: %s' % w)
        print(' Press Ctrl-C at any time to stop and save the results.')
        if K.HAVE_NUMBA:
            print(' Compiling kernels (first run only, cached afterwards)...', flush=True)
    if not inp.systems:
        sys.exit('Nothing to do: no crystal system selected.')
    if args.auto:
        res = run_auto(inp, opts, stem, args)
    else:
        res = run_job(inp, opts, refine_zero=not args.no_zero, top=args.top)
        write_outputs(res, stem)
        if not args.quiet:
            print_summary(res)
    if not args.no_gui:
        from . import gui
        ok, why = gui.available()
        if ok:
            gui.show(res, stem, refine_zero=not args.no_zero, top=args.top)
        elif not args.quiet:
            print(' (results window not shown: %s)' % why)
    return 0


if __name__ == '__main__':
    sys.exit(main())
