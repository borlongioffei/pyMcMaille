# SPDX-License-Identifier: GPL-3.0-or-later
# pyMcMaille (McMaille 5.0) by Samuele Fanetti -- https://github.com/borlongioffei/pyMcMaille
# Tests -- run with:  python -m pytest tests
import math
import os
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from mcmaille import crystal as C           # noqa: E402
from mcmaille import inputfile, search as S  # noqa: E402
from mcmaille import kernels as K           # noqa: E402

EXAMPLE = os.path.join(ROOT, 'examples', 'example_of_input.dat')


def test_parse_example():
    inp = inputfile.read_input(EXAMPLE)
    assert inp.title == '1.85'
    assert inp.wavelength == pytest.approx(0.49499)
    assert inp.ngrid == 0
    assert inp.nsys == [0, 0, 0, 0, 1, 0]
    assert inp.w == pytest.approx(0.1) and inp.nind == 3
    assert inp.limits[8:10] == [112.0, 113.5]
    assert inp.ntests == 90000000 and inp.nruns == 1
    assert len(inp.tth) == 19


def test_metric_roundtrip():
    for sysid, p in [(K.CUBIC, [8.1]), (K.HEXAGONAL, [6.3, 9.8]),
                     (K.TETRAGONAL, [5.6, 12.3]), (K.ORTHORHOMBIC, [11.0, 3.4, 10.0]),
                     (K.MONOCLINIC, [10.4, 18.8, 6.8, 106.5]),
                     (K.TRICLINIC, [7.6, 5.5, 5.1, 89.8, 75.0, 62.4])]:
        cell = C.params_to_cell(sysid, p)
        gc = C.cell_to_gc(sysid, cell)
        back = C.gc_to_cell(sysid, gc)
        assert np.allclose(back, cell, atol=1e-9)


def _reference_rp(prob, sysid, cell, hkl):
    """Direct transcription of FORTRAN CALCUL1 (2theta space)."""
    g6 = C.cell_to_g6(cell)
    q = C.full_design(hkl) @ g6
    th = C.two_theta(q[q <= prob.qcut], prob.lam)
    used = np.zeros(len(th), bool)
    s = sind = 0.0
    n = 0
    for j in range(prob.n):
        demax, best = prob.w2[j], -1
        for k in range(len(th)):
            if not used[k] and prob.tto[j] - prob.w2[j] <= th[k] <= prob.tto[j] + prob.w2[j]:
                d = abs(th[k] - prob.tto[j])
                if d <= demax:
                    demax, best = d, k
        if best >= 0:
            used[best] = True
            n += 1
            s += prob.iobs[j] * (1 - demax / prob.w2[j])
            sind += prob.iobs[j]
    return 1 - s / prob.iobs.sum(), 1 - s / sind, n


def test_kernel_matches_fortran_cost_function():
    inp = inputfile.read_input(EXAMPLE)
    prob = S.Problem(inp)
    sysid = K.MONOCLINIC
    hkl = C.file_hkl_list(sysid, prob.n)
    X = C.design_matrix(sysid, hkl)
    cell = np.array([14.4615, 5.4982, 11.6183, 90, 112.473, 90])
    gc = C.cell_to_gc(sysid, cell)
    assign = np.empty(prob.n, np.int64)
    st, rp, rp2, ni = K.evaluate_once(gc, X, len(hkl), *prob.kernel_args()[:12],
                                      1.0, assign)
    rrp, rrp2, rni = _reference_rp(prob, sysid, cell, hkl)
    assert st == 0 and ni == rni == 17
    assert rp == pytest.approx(rrp, abs=1e-12)
    assert rp2 == pytest.approx(rrp2, abs=1e-12)


def _synthetic(tmp_path, cell, cen, lam=1.54056, n=20):
    q, hkl = C.complete_lines(K.TRICLINIC, np.array(cell, float), 1.0, cen)
    tt = C.two_theta(q, lam)
    tt = np.unique(np.round(tt[np.isfinite(tt)], 4))[:n]
    path = tmp_path / 'synt.dat'
    with open(path, 'w') as f:
        f.write('synthetic\n%.5f 0.0 -3\n' % lam)
        for i, t in enumerate(tt):
            f.write('%.4f %.1f\n' % (t, 50 + 30 * math.sin(i)))
    return path


@pytest.mark.parametrize('cell,cen,system', [
    ([8.082] * 3 + [90, 90, 90], 'F', 'cubic'),
    ([5.614, 5.614, 12.326, 90, 90, 90], 'I', 'tetragonal'),
])
def test_blackbox_finds_cell(tmp_path, cell, cen, system):
    path = _synthetic(tmp_path, cell, cen)
    env = dict(os.environ, PYTHONPATH=ROOT)
    subprocess.run([sys.executable, '-m', 'mcmaille', str(path), '-q', '--seed', '3',
                    '--no-gui'],
                   check=True, env=env, timeout=600)
    import csv
    rows = list(csv.DictReader(open(tmp_path / 'synt_cells.csv')))
    top = rows[0]
    assert top['system'] == system and top['lattice'] == cen
    assert float(top['a']) == pytest.approx(cell[0], rel=1e-3)
    assert (tmp_path / 'synt_report.txt').exists()
    assert not list(tmp_path.glob('*.cif'))


def test_write_input_roundtrip(tmp_path):
    inp = inputfile.read_input(os.path.join(ROOT, 'examples', 'example_of_input.dat'))
    keep = [j for j in range(len(inp.raw_pos)) if j not in (2, 3)]
    out = tmp_path / 'new.dat'
    inputfile.write_input(str(out), inp, include=keep)
    again = inputfile.read_input(str(out))
    assert again.systems == inp.systems
    assert again.limits == inp.limits
    assert len(again.tth) == len(keep)
    assert again.tth[2] == pytest.approx(inp.tth[4])


def test_results_window(tmp_path):
    from mcmaille import gui
    ok, why = gui.available()
    if not ok:
        pytest.skip(why)
    from mcmaille import search as S
    from mcmaille.cli import run_job
    inp = inputfile.read_input(os.path.join(ROOT, 'examples', 'example_of_input.dat'))
    res = run_job(inp, S.Options(seed=1, quiet=True))
    w = gui.ResultsWindow(res, str(tmp_path / 'ex'))
    try:
        w.root.update()
        assert len(w.cells) >= 1
        assert len(w._icons) == 6          # window icon loaded from mcmaille/data
        # peak <-> reflection linking
        w.tree.selection_set('4')
        w.root.update()
        k = int(w.assign[4])
        assert k >= 0 and w.peak_of_line[k] == 4
        # exclusion and rerun input
        w._toggle(2)
        new, inc = w._build_input()
        assert 2 not in inc and len(new.tth) == len(inp.raw_pos) - 1
        # editing the cell changes the reflections
        before = w.lines_tt.copy()
        e = w.cell_entries['beta']
        e.delete(0, 'end')
        e.insert(0, '113.0')
        w._apply_cell()
        assert w.edited and not (len(before) == len(w.lines_tt)
                                 and abs(before - w.lines_tt).max() < 1e-6)
    finally:
        w.root.destroy()


def _mono_reflections():
    from mcmaille import analysis as A
    inp = inputfile.read_input(os.path.join(ROOT, 'examples', 'example_of_input.dat'))
    prob = S.Problem(inp)
    cell = np.array([14.4624, 5.4955, 11.6053, 90, 112.396, 90])
    q, hkl = C.complete_lines(K.MONOCLINIC, cell, prob.qcut * 1.05, 'P')
    asg = A.greedy_assign(C.two_theta(q, inp.wavelength), prob.tto, A.NARROW * prob.w2)
    return inp, cell, hkl[asg[asg >= 0]]


def test_esd_calibration():
    """The esd's of the final refinement match the scatter of repeated
    refinements of simulated noisy patterns, and the 95 % intervals cover."""
    import dataclasses
    from mcmaille import analysis as A
    inp, cell, H = _mono_reflections()
    lam, sigma = inp.wavelength, 0.005
    tt0 = np.sort(C.two_theta(C.design_matrix(K.MONOCLINIC, H) @
                              C.cell_to_gc(K.MONOCLINIC, cell), lam))
    v_true = C.volume(cell)
    rng = np.random.default_rng(1)
    vols, esds, inside = [], [], 0
    for _ in range(300):
        tto = np.sort(tt0 + rng.normal(0, sigma, len(tt0)))
        x = dataclasses.replace(inp, tth=list(tto), intensity=[1.0] * len(tto),
                                width=[0.1] * len(tto), nind=0)
        out = A.refine_final(S.Problem(x), K.MONOCLINIC, cell, 'P', True)
        v = C.volume(out['cell'])
        vols.append(v)
        esds.append(out['volume_esd'])
        inside += abs(v - v_true) <= out['t95'] * out['volume_esd']
    ratio = np.mean(esds) / np.std(vols, ddof=1)
    assert 0.8 < ratio < 1.2
    assert 0.88 < inside / 300 < 0.99


def test_zero_sensitivity():
    """With the zero fixed, dV/dzero reported = numerical derivative."""
    import dataclasses
    from mcmaille import analysis as A
    inp, cell, _ = _mono_reflections()
    r0 = A.refine_final(S.Problem(inp), K.MONOCLINIC, cell, 'P', False)
    x = dataclasses.replace(inp, tth=list(np.array(inp.tth) + 0.002))
    r1 = A.refine_final(S.Problem(x), K.MONOCLINIC, cell, 'P', False)
    dv = C.volume(r1['cell']) - C.volume(r0['cell'])
    assert dv == pytest.approx(0.002 * r0['dzero'][6], rel=0.05)
    assert r0['dof'] == r0['nref'] - 4 and not r0['zero_refined']


def test_t95():
    from mcmaille.analysis import t95
    assert t95(1) == pytest.approx(12.706)
    assert t95(35) == pytest.approx(2.030, abs=0.003)
    assert t95(10 ** 6) == pytest.approx(1.960, abs=0.001)


@pytest.mark.parametrize('ngrid,line,hint', [
    (1, '90000000 1', 'Ntests Nruns'),     # Monte Carlo line left in a grid input
    (0, '0.02 0.05', 'Spar Sang'),         # grid line in a Monte Carlo input
    (2, '0.02 0.05', 'line missing'),      # Ngrid 2 without the Ntests line
])
def test_wrong_control_line(tmp_path, ngrid, line, hint):
    src = open(os.path.join(ROOT, 'examples', 'example_of_input.dat')).read().splitlines()
    out = []
    for ln in src:
        if ln.startswith('0.49499'):
            ln = '0.49499  0.0000 %d' % ngrid
        elif ln.startswith('90000000'):
            ln = line
        out.append(ln)
    p = tmp_path / 'bad.dat'
    p.write_text('\n'.join(out) + '\n')
    with pytest.raises(inputfile.InputError, match=hint):
        inputfile.read_input(str(p))


def test_grid_input_accepted(tmp_path):
    src = open(os.path.join(ROOT, 'examples', 'example_of_input.dat')).read()
    src = src.replace('0.49499  0.0000 0', '0.49499  0.0000 1').replace('90000000 1', '0.05 0.1')
    p = tmp_path / 'grid.dat'
    p.write_text(src)
    inp = inputfile.read_input(str(p))
    assert inp.ngrid == 1 and inp.spar == 0.05 and inp.sang == 0.1 and len(inp.tth) == 19


def test_documented_examples():
    """examples/monoclinic_mc.dat and monoclinic_grid.dat (README, input
    section) differ only in Ngrid and in the line after the limits."""
    mc = inputfile.read_input(os.path.join(ROOT, 'examples', 'monoclinic_mc.dat'))
    gr = inputfile.read_input(os.path.join(ROOT, 'examples', 'monoclinic_grid.dat'))
    assert (mc.ngrid, mc.ntests, mc.nruns) == (0, 90000000, 1)
    assert (gr.ngrid, gr.spar, gr.sang) == (1, 0.05, 0.1)
    for f in ('title', 'wavelength', 'zero', 'systems', 'w', 'nind', 'limits',
              'vmin', 'vmax', 'rmin', 'rmax', 'tth', 'intensity'):
        assert getattr(mc, f) == getattr(gr, f), f
    assert len(mc.tth) == 19


def test_icon_files():
    from mcmaille import crystal
    for name in ['icon.svg', 'icon.ico'] + ['icon_%d.png' % s for s in (16, 24, 32, 48, 64,
                                                                         128, 256)]:
        assert os.path.getsize(os.path.join(crystal.DATA_DIR, name)) > 0, name


def test_auto_mode(tmp_path):
    """--auto: pass 1, calibration, pass 2; reports, -auto.dat, same lattice."""
    import shutil
    src = os.path.join(ROOT, 'examples', 'monoclinic_mc.dat')
    shutil.copy(src, tmp_path / 'mc.dat')
    out = subprocess.run([sys.executable, '-m', 'mcmaille', 'mc', '--auto', '--no-gui',
                          '--seed', '1', '-q'], cwd=tmp_path, capture_output=True, text=True,
                         env=dict(os.environ, PYTHONPATH=ROOT))
    assert out.returncode == 0, out.stderr
    for f in ('mc_report.txt', 'mc_pass1_report.txt', 'mc-auto.dat', 'mc_cells.csv'):
        assert (tmp_path / f).exists(), f
    rep = (tmp_path / 'mc_report.txt').read_text()
    assert 'AUTOMATIC PARAMETERS (--auto)' in rep
    assert 'both passes give the same lattice' in rep
    a = inputfile.read_input(str(tmp_path / 'mc-auto.dat'))
    assert a.rmin == -1 and a.nruns >= 3 and 0.20 <= a.rmax <= 0.45
    assert 0.06 < a.w < 0.14            # 16 x sigma_eff, sigma about 0.0056 deg


def test_auto_measure_sigma():
    """The precision measured on a cell recovers the noise of a simulated pattern."""
    import dataclasses
    import types
    from mcmaille import auto
    inp, cell, H = _mono_reflections()
    tt0 = np.sort(C.two_theta(C.design_matrix(K.MONOCLINIC, H) @
                              C.cell_to_gc(K.MONOCLINIC, cell), inp.wavelength))
    rng = np.random.default_rng(7)
    est = []
    for _ in range(60):
        tto = np.sort(tt0 + rng.normal(0, 0.004, len(tt0)))
        x = dataclasses.replace(inp, tth=list(tto), intensity=[1.0] * len(tto),
                                width=[0.1] * len(tto), nind=0)
        prob = S.Problem(x)
        sol = types.SimpleNamespace(sysid=K.MONOCLINIC, centring='P',
                                    analysis=dict(cell=cell, zero=0.0, zero_refined=False))
        est.append(auto.measure(prob, sol)['sigma'])
    assert 0.0034 < np.mean(est) < 0.0046
