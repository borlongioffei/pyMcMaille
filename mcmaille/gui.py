# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""Results window (Tk + matplotlib).

* the input lines drawn as Lorentzians (FWHM = W, height = intensity) and
  the reflections calculated for the selected cell (tick marks below);
* a drop-down list with the first (at most 10) cells found;
* the list of input peaks: click the box to include / exclude a peak for
  the next run; selecting a peak highlights it and its reflection(s) in the
  plot, clicking a peak or a reflection in the plot selects the peak;
* the cell parameters of the selected cell can be edited (the reflections
  are recalculated);
* the crystal systems to search, the search limits and all the control
  parameters can be changed, and the program run again (Run / Stop).
"""
import dataclasses
import math
import os
import queue
import sys
import threading
import traceback

import numpy as np

from . import (__version__, AFFILIATION, AUTHOR, FULL_NAME, ORIGINAL_AUTHOR,
               ORIGINAL_URL, REPOSITORY)
from . import analysis as A
from . import crystal as C
from . import inputfile
from . import kernels as K

SYS_LABELS = [(K.CUBIC, 'cubic'), (K.HEXAGONAL, 'hexagonal / trigonal'),
              (K.RHOMBOHEDRAL, 'rhombohedral'), (K.TETRAGONAL, 'tetragonal'),
              (K.ORTHORHOMBIC, 'orthorhombic'), (K.MONOCLINIC, 'monoclinic'),
              (K.TRICLINIC, 'triclinic')]
SYS_NAME = {k: v['name'] for k, v in C.SYSTEMS.items()}
MODES = [('Monte Carlo (Ngrid 0)', 0, False, False),
         ('Grid search (Ngrid 1)', 1, False, False),
         ('Monte Carlo + grid (Ngrid 2)', 2, False, False),
         ('Black box (Ngrid 3)', 3, True, False),
         ('Black box + grid (Ngrid 4)', 3, True, True)]
MAX_CELLS = 10
CHECK, NOCHECK = '☑', '☐'


def available():
    """(True, '') if the window can be shown, else (False, reason)."""
    try:
        import tkinter  # noqa: F401
    except ImportError:
        return False, 'tkinter is missing (Debian/Ubuntu: sudo apt install python3-tk)'
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return False, 'matplotlib is missing (pip install matplotlib)'
    if sys.platform.startswith('linux') and not (os.environ.get('DISPLAY')
                                                 or os.environ.get('WAYLAND_DISPLAY')):
        return False, 'no graphical display'
    return True, ''


def show(res, stem, refine_zero=True, top=3):
    win = ResultsWindow(res, stem, refine_zero, top)
    win.mainloop()


def _lorentz(x, x0, fwhm, height):
    g = 0.5 * fwhm
    return height / (1.0 + ((x - x0) / g) ** 2)


class ResultsWindow:
    def __init__(self, res, stem, refine_zero=True, top=3):
        import tkinter as tk
        from tkinter import ttk
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import (FigureCanvasTkAgg,
                                                       NavigationToolbar2Tk)
        self.tk, self.ttk = tk, ttk
        self.stem = stem
        self.refine_zero = refine_zero
        self.top = top
        self.file_inp = res.inp                 # the input as read from the file
        self.run_no = 1
        self.worker = None
        self.searcher_box = []
        self.msgq = queue.Queue()
        self.hl_artists = []
        self.sel_peak = None
        self.sel_tick = None
        self._syncing = False

        # all peaks of the file; inclusion flags
        n = len(res.inp.raw_pos)
        nused = len(res.inp.tth)
        self.included = [i < nused for i in range(n)]

        self.root = tk.Tk(className='pyMcMaille')
        self._icons = self._set_icon()
        self.root.title('pyMcMaille %s  by %s  -  %s' % (__version__, AUTHOR,
                                                   os.path.basename(res.inp.path)))
        self.root.geometry('1500x930')
        self.root.protocol('WM_DELETE_WINDOW', self._on_close)

        style = ttk.Style(self.root)
        if 'clam' in style.theme_names() and sys.platform.startswith('linux'):
            style.theme_use('clam')
        # bottom bar: run / stop / save / report + status
        bar = ttk.Frame(self.root, padding=(6, 4))
        bar.pack(side=tk.BOTTOM, fill=tk.X)
        self.btn_run = ttk.Button(bar, text='▶  Run', command=self._on_run)
        self.btn_stop = ttk.Button(bar, text='■  Stop', command=self._on_stop,
                                   state=tk.DISABLED)
        self.btn_run.pack(side=tk.LEFT)
        self.btn_stop.pack(side=tk.LEFT, padx=4)
        ttk.Button(bar, text='Save .dat ...', command=self._on_save).pack(side=tk.LEFT, padx=4)
        ttk.Button(bar, text='Show report', command=self._on_report).pack(side=tk.LEFT, padx=4)
        ttk.Button(bar, text='About', command=self._on_about).pack(side=tk.LEFT, padx=4)
        self.prog = ttk.Progressbar(bar, mode='indeterminate', length=140)
        self.prog.pack(side=tk.RIGHT)
        self.status = tk.StringVar(value='')
        ttk.Label(bar, textvariable=self.status, anchor='w').pack(side=tk.LEFT, padx=10,
                                                                 fill=tk.X, expand=True)

        # ---------------- layout ----------------
        main = ttk.PanedWindow(self.root, orient=tk.HORIZONTAL)
        main.pack(fill=tk.BOTH, expand=True)
        left = ttk.Frame(main)
        right = ttk.Frame(main, width=560)
        main.add(left, weight=3)
        main.add(right, weight=2)

        # plot
        self.fig = Figure(figsize=(9, 6), dpi=100)
        gs = self.fig.add_gridspec(2, 1, height_ratios=[4, 1], hspace=0.05)
        self.ax = self.fig.add_subplot(gs[0])
        self.ax2 = self.fig.add_subplot(gs[1], sharex=self.ax)
        self.canvas = FigureCanvasTkAgg(self.fig, master=left)
        self.toolbar = NavigationToolbar2Tk(self.canvas, left, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(side=tk.BOTTOM, fill=tk.X)
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)
        self.canvas.mpl_connect('button_press_event', self._on_plot_click)

        nb = ttk.Notebook(right)
        nb.pack(fill=tk.BOTH, expand=True)
        self.nb = nb
        tab1 = ttk.Frame(nb, padding=6)
        tab2 = ttk.Frame(nb, padding=6)
        tab3 = ttk.Frame(nb, padding=6)
        nb.add(tab1, text='Cells and peaks')
        nb.add(tab2, text='Search setup')
        nb.add(tab3, text='Log')
        self._build_cells_tab(tab1)
        self._build_setup_tab(tab2)
        self._build_log_tab(tab3)

        self._load_result(res, first=True)
        self._fill_setup(self.file_inp)
        self.root.after(100, self._poll)

    def mainloop(self):
        self.root.mainloop()

    def _set_icon(self):
        """Window icon (title bar, taskbar, dialogs) from mcmaille/data."""
        import tkinter as tk
        icons = []
        for size in (256, 128, 64, 48, 32, 16):
            path = os.path.join(C.DATA_DIR, 'icon_%d.png' % size)
            try:
                icons.append(tk.PhotoImage(master=self.root, file=path))
            except Exception:
                pass
        if icons:
            try:
                self.root.iconphoto(True, *icons)
            except Exception:
                pass
        return icons

    # ======================================================================
    #  Tab 1: cell selector, cell editor, peak list
    # ======================================================================
    def _build_cells_tab(self, f):
        tk, ttk = self.tk, self.ttk
        ttk.Label(f, text='Cell (first %d found):' % MAX_CELLS).pack(anchor='w')
        self.cell_var = tk.StringVar()
        self.combo = ttk.Combobox(f, textvariable=self.cell_var, state='readonly',
                                  font=('TkFixedFont', 9))
        self.combo.pack(fill=tk.X, pady=(0, 4))
        self.combo.bind('<<ComboboxSelected>>', lambda e: self._select_cell(self.combo.current()))

        self.info = tk.Text(f, height=6, wrap='word', font=('TkFixedFont', 9),
                            relief='flat', background=self.root.cget('background'))
        self.info.pack(fill=tk.X)
        self.info.configure(state=tk.DISABLED)

        ed = ttk.LabelFrame(f, text='Cell parameters (edit and Apply to recalculate)',
                            padding=4)
        ed.pack(fill=tk.X, pady=4)
        self.cell_entries = {}
        names = ['a', 'b', 'c', 'alpha', 'beta', 'gamma', 'zero']
        for i, nm in enumerate(names):
            r, c = divmod(i, 4)
            ttk.Label(ed, text=nm).grid(row=r, column=2 * c, sticky='e', padx=(6, 2))
            e = ttk.Entry(ed, width=10)
            e.grid(row=r, column=2 * c + 1, sticky='w')
            e.bind('<Return>', lambda ev: self._apply_cell())
            self.cell_entries[nm] = e
        bf = ttk.Frame(ed)
        bf.grid(row=2, column=0, columnspan=8, sticky='w', pady=(4, 0))
        ttk.Button(bf, text='Apply', command=self._apply_cell).pack(side=tk.LEFT)
        ttk.Button(bf, text='Reset', command=lambda: self._select_cell(self.cur)).pack(
            side=tk.LEFT, padx=4)
        ttk.Button(bf, text='Use as search limits', command=self._limits_from_cell).pack(
            side=tk.LEFT, padx=4)
        ttk.Label(bf, text='±').pack(side=tk.LEFT)
        self.lim_pct = ttk.Entry(bf, width=4)
        self.lim_pct.insert(0, '2')
        self.lim_pct.pack(side=tk.LEFT)
        ttk.Label(bf, text='% /').pack(side=tk.LEFT)
        self.lim_deg = ttk.Entry(bf, width=4)
        self.lim_deg.insert(0, '1')
        self.lim_deg.pack(side=tk.LEFT)
        ttk.Label(bf, text='deg').pack(side=tk.LEFT)

        pf = ttk.LabelFrame(f, text='Input peaks  (click the box to include / exclude '
                                    'a peak for the next run)', padding=4)
        pf.pack(fill=tk.BOTH, expand=True, pady=4)
        cols = ('use', 'n', 'tt', 'd', 'I', 'W', 'hkl', 'delta')
        heads = ('use', '#', '2θ', 'd (Å)', 'I', 'W', 'hkl', 'Δ2θ')
        widths = (40, 35, 75, 75, 60, 50, 110, 70)
        tv = ttk.Treeview(pf, columns=cols, show='headings', selectmode='browse')
        for c_, h, w in zip(cols, heads, widths):
            tv.heading(c_, text=h)
            tv.column(c_, width=w, anchor='center', stretch=(c_ == 'hkl'))
        sb = ttk.Scrollbar(pf, orient='vertical', command=tv.yview)
        tv.configure(yscrollcommand=sb.set)
        tv.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        sb.pack(side=tk.LEFT, fill=tk.Y)
        tv.tag_configure('unindexed', foreground='#c0392b')
        tv.tag_configure('excluded', foreground='#9a9a9a')
        tv.bind('<Button-1>', self._on_tree_click)
        tv.bind('<<TreeviewSelect>>', self._on_tree_select)
        tv.bind('<space>', lambda e: self._toggle_selected())
        self.tree = tv
        bb = ttk.Frame(f)
        bb.pack(fill=tk.X)
        ttk.Button(bb, text='Include all', command=lambda: self._set_all(True)).pack(side=tk.LEFT)
        ttk.Button(bb, text='Exclude all', command=lambda: self._set_all(False)).pack(
            side=tk.LEFT, padx=4)
        ttk.Button(bb, text='Exclude unindexed', command=self._exclude_unindexed).pack(
            side=tk.LEFT)
        self.npk_var = tk.StringVar()
        ttk.Label(bb, textvariable=self.npk_var).pack(side=tk.RIGHT)

    # ======================================================================
    #  Tab 2: search setup
    # ======================================================================
    def _build_setup_tab(self, f):
        tk, ttk = self.tk, self.ttk
        mf = ttk.Frame(f)
        mf.pack(fill=tk.X)
        ttk.Label(mf, text='Mode').pack(side=tk.LEFT)
        self.mode_var = tk.StringVar()
        self.mode_combo = ttk.Combobox(mf, textvariable=self.mode_var, state='readonly',
                                       values=[m[0] for m in MODES], width=30)
        self.mode_combo.pack(side=tk.LEFT, padx=6)
        self.mode_combo.bind('<<ComboboxSelected>>', lambda e: self._update_states())

        sf = ttk.LabelFrame(f, text='Crystal systems searched', padding=4)
        sf.pack(fill=tk.X, pady=4)
        self.sys_vars = {}
        for i, (sid, lab) in enumerate(SYS_LABELS):
            v = tk.BooleanVar()
            ttk.Checkbutton(sf, text=lab, variable=v).grid(row=i // 3, column=i % 3,
                                                           sticky='w', padx=4)
            self.sys_vars[sid] = v

        pf = ttk.LabelFrame(f, text='Control parameters', padding=4)
        pf.pack(fill=tk.X, pady=4)
        self.par = {}
        params = [('wavelength', 'Wavelength (Å)'), ('zero', 'Zero point (deg)'),
                  ('w', 'W column width (deg)'), ('nind', 'Nind (unindexed allowed)'),
                  ('rmin', 'Rmin (stop)'), ('rmax', 'Rmax (keep; <0 dynamic)'),
                  ('rmaxref', 'Rmaxref'), ('ntests', 'Ntests (<0 scaled)'),
                  ('nruns', 'Nruns'), ('spar', 'Spar (grid, Å)'),
                  ('sang', 'Sang (grid, deg)'), ('tlimit', 'Time limit (s, 0 = none)')]
        for i, (key, lab) in enumerate(params):
            r, c = divmod(i, 2)
            ttk.Label(pf, text=lab).grid(row=r, column=2 * c, sticky='e', padx=(6, 2), pady=1)
            e = ttk.Entry(pf, width=12)
            e.grid(row=r, column=2 * c + 1, sticky='w')
            self.par[key] = e

        lf = ttk.LabelFrame(f, text='Search limits (manual modes)', padding=4)
        lf.pack(fill=tk.X, pady=4)
        ttk.Label(lf, text='min').grid(row=0, column=1)
        ttk.Label(lf, text='max').grid(row=0, column=2)
        self.lim = {}
        rows = [('a', 'a (Å)'), ('b', 'b (Å)'), ('c', 'c (Å)'),
                ('alpha', 'α (deg)'), ('beta', 'β (deg)'), ('gamma', 'γ (deg)'),
                ('V', 'V (Å³)')]
        for i, (key, lab) in enumerate(rows, start=1):
            ttk.Label(lf, text=lab).grid(row=i, column=0, sticky='e', padx=(6, 4))
            e1 = ttk.Entry(lf, width=11)
            e2 = ttk.Entry(lf, width=11)
            e1.grid(row=i, column=1, padx=2, pady=1)
            e2.grid(row=i, column=2, padx=2, pady=1)
            self.lim[key] = (e1, e2)
        ttk.Label(lf, text='cubic: a;  hexagonal, rhombohedral, tetragonal: a and c;  '
                           'orthorhombic: a, b, c;\nmonoclinic: a, b, c and beta;  '
                           'triclinic: all six parameters.',
                  foreground='#555').grid(row=len(rows) + 1, column=0, columnspan=3,
                                          sticky='w', padx=6, pady=(4, 0))
        ttk.Button(f, text='Reset to the values of the input file',
                   command=lambda: self._fill_setup(self.file_inp)).pack(anchor='w', pady=6)
        ttk.Label(f, text='Black box mode sets the search limits and the number of tests\n'
                          'automatically from the d spacings (first 20 included peaks).',
                  foreground='#555').pack(anchor='w')

    def _build_log_tab(self, f):
        tk, ttk = self.tk, self.ttk
        self.log = tk.Text(f, wrap='none', font=('TkFixedFont', 9))
        sb = ttk.Scrollbar(f, orient='vertical', command=self.log.yview)
        self.log.configure(yscrollcommand=sb.set)
        self.log.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        sb.pack(side=tk.LEFT, fill=tk.Y)

    def _log(self, text):
        self.log.insert('end', text + '\n')
        self.log.see('end')

    # ======================================================================
    #  Loading a result
    # ======================================================================
    def _load_result(self, res, first=False):
        self.res = res
        inp = res.inp
        # display positions / widths of all the peaks of the file
        self.tt_all = np.array(inputfile.peaks_to_tth(inp, self.file_inp.raw_pos,
                                                      inp.wavelength, inp.zero,
                                                      self.file_inp.given_as_d))
        if inp.w > 0:
            self.w_all = np.full(len(self.tt_all), inp.w)
        else:
            self.w_all = np.array(self.file_inp.raw_width) * (-inp.w)
        self.i_all = np.array(self.file_inp.raw_intensity, dtype=float)
        self.lam = inp.wavelength
        self.cells = [s for s in res.ranked if s.analysis.get('same_as') is None][:MAX_CELLS]
        vals = []
        for i, s in enumerate(self.cells, start=1):
            a = s.analysis
            c = a['cell']
            vals.append('%2d. %-12s %s  a=%.4f b=%.4f c=%.4f  %.2f %.2f %.2f  V=%.1f  '
                        '%d/%d  Score %.1f' % (i, SYS_NAME[s.sysid], s.centring, c[0], c[1],
                                               c[2], c[3], c[4], c[5], a['volume'],
                                               a['n_indexed'], a['n_peaks'], a['score']))
        self.combo.configure(values=vals)
        self._fill_tree()
        if self.cells:
            self.combo.current(0)
            self._select_cell(0)
        else:
            self.cur = None
            self.lines_tt = np.zeros(0)
            self.lines_hkl = np.zeros((0, 3), int)
            self.assign = np.full(len(self.tt_all), -1)
            self.cell_var.set('no cell found')
            self._set_info('No cell satisfying the criteria was found.\n'
                           'Change the limits, W, Nind or the peak selection and Run again.')
            self._update_tree_columns()
            self._redraw()

    # ======================================================================
    #  Selected cell: lines, assignment, plot
    # ======================================================================
    def _select_cell(self, idx):
        if idx is None or idx < 0 or idx >= len(self.cells):
            return
        self.cur = idx
        sol = self.cells[idx]
        a = sol.analysis
        self.cur_sys, self.cur_cen = sol.sysid, sol.centring
        self.cur_cell = np.array(a['cell'], dtype=float)
        self.cur_zero = float(a['zero'])
        self.edited = False
        for i, nm in enumerate(['a', 'b', 'c', 'alpha', 'beta', 'gamma']):
            e = self.cell_entries[nm]
            e.configure(state='normal')
            e.delete(0, 'end')
            e.insert(0, '%.5f' % self.cur_cell[i] if i < 3 else '%.4f' % self.cur_cell[i])
        e = self.cell_entries['zero']
        e.delete(0, 'end')
        e.insert(0, '%.4f' % self.cur_zero)
        self._editable_params()
        self._compute_lines()
        self._show_info()
        self._update_tree_columns()
        self.sel_tick = None
        self._redraw()
        if self.sel_peak is not None:
            self._highlight()

    def _editable_params(self):
        free = {K.CUBIC: ['a'], K.HEXAGONAL: ['a', 'c'], K.RHOMBOHEDRAL: ['a', 'c'],
                K.TETRAGONAL: ['a', 'c'], K.ORTHORHOMBIC: ['a', 'b', 'c'],
                K.MONOCLINIC: ['a', 'b', 'c', 'beta'],
                K.TRICLINIC: ['a', 'b', 'c', 'alpha', 'beta', 'gamma']}[self.cur_sys]
        for nm in ['a', 'b', 'c', 'alpha', 'beta', 'gamma']:
            self.cell_entries[nm].configure(state='normal' if nm in free else 'disabled')

    def _apply_cell(self):
        if self.cur is None:
            return
        from tkinter import messagebox
        try:
            v = {nm: float(self.cell_entries[nm].get()) for nm in self.cell_entries}
        except ValueError:
            messagebox.showerror('Cell', 'Please enter numbers.')
            return
        s = self.cur_sys
        cell = np.array([v['a'], v['b'], v['c'], v['alpha'], v['beta'], v['gamma']])
        if s == K.CUBIC:
            cell = np.array([v['a']] * 3 + [90.0] * 3)
        elif s in (K.HEXAGONAL, K.RHOMBOHEDRAL):
            cell = np.array([v['a'], v['a'], v['c'], 90.0, 90.0, 120.0])
        elif s == K.TETRAGONAL:
            cell = np.array([v['a'], v['a'], v['c'], 90.0, 90.0, 90.0])
        elif s == K.ORTHORHOMBIC:
            cell[3:] = 90.0
        elif s == K.MONOCLINIC:
            cell[3] = cell[5] = 90.0
        if C.cell_to_g6(cell) is None:
            messagebox.showerror('Cell', 'These parameters do not define a valid cell.')
            return
        self.cur_cell = cell
        self.cur_zero = v['zero']
        self.edited = True
        self._compute_lines()
        self._show_info()
        self._update_tree_columns()
        self.sel_tick = None
        self._redraw()
        if self.sel_peak is not None:
            self._highlight()

    def _compute_lines(self):
        """Reflections of the current cell (in the frame of the observed
        2theta values) and their assignment to the input peaks."""
        tmax = float(np.max(self.tt_all + 3 * self.w_all))
        tmax = min(tmax, 179.0)
        qmax = C.q_from_two_theta(tmax - self.cur_zero, self.lam)
        q, hkl = C.complete_lines(self.cur_sys, self.cur_cell, float(qmax), self.cur_cen)
        tt = C.two_theta(q, self.lam) - self.cur_zero
        ok = np.isfinite(tt)
        self.lines_tt, self.lines_hkl = tt[ok], hkl[ok]
        tol = A.NARROW * self.w_all / 2.0
        inc = np.array(self.included)
        n = len(self.tt_all)
        self.assign = np.full(n, -1)
        if inc.any() and len(self.lines_tt):
            idx = np.where(inc)[0]
            a = A.greedy_assign(self.lines_tt, self.tt_all[idx], tol[idx])
            self.assign[idx] = a
        # excluded peaks: nearest line within tolerance (information only)
        for j in np.where(~inc)[0]:
            if len(self.lines_tt):
                k = int(np.argmin(np.abs(self.lines_tt - self.tt_all[j])))
                if abs(self.lines_tt[k] - self.tt_all[j]) <= tol[j]:
                    self.assign[j] = k
        self.peak_of_line = {int(k): j for j, k in enumerate(self.assign)
                             if k >= 0 and inc[j]}

    def _set_info(self, text):
        self.info.configure(state='normal')
        self.info.delete('1.0', 'end')
        self.info.insert('1.0', text)
        self.info.configure(state='disabled')

    def _show_info(self):
        sol = self.cells[self.cur]
        a = sol.analysis
        c = self.cur_cell
        inc = np.array(self.included)
        nidx = int(np.sum((self.assign >= 0) & inc))
        if self.edited:
            idx = np.where(inc)[0]
            rp, _, _, _ = A.mcmaille_rp(self.lines_tt, self.tt_all[idx],
                                        self.w_all[idx] / 2.0, self.i_all[idx], 1.0)
            fom = 'EDITED cell:  indexed %d/%d (W/6)   Rp = %.4f' % (nidx, int(inc.sum()), rp)
        else:
            fom = ('M(%d) = %.1f   F(%d) = %.1f   Rp = %.4f   Score = %.1f   found %d time(s)'
                   % (a['n_fom'], a['m20'], a['n_fom'], a['f20'], a['rp_best'],
                      a['score'], sol.nsol))
        if self.edited or not a.get('dof'):
            cells = ('a = %.5f  b = %.5f  c = %.5f\nalpha = %.3f  beta = %.3f  gamma = %.3f'
                     '   V = %.2f A^3\nzero shift %.4f deg' % (*c, C.volume(c), self.cur_zero))
        else:
            from .output import fmt_esd, value_sigma
            e = a['esd']
            vs, ss, dec = value_sigma(a['volume'], a['volume_esd'])
            t = a['t95']
            cells = ('a = %s  b = %s  c = %s\nalpha = %s  beta = %s  gamma = %s\n'
                     'V = %s \u00b1 %s A^3 (95%%: %.*f-%.*f)   zero %s deg'
                     % (fmt_esd(c[0], e[0]), fmt_esd(c[1], e[1]), fmt_esd(c[2], e[2]),
                        fmt_esd(c[3], e[3], 3), fmt_esd(c[4], e[4], 3), fmt_esd(c[5], e[5], 3),
                        vs, ss, dec, a['volume'] - t * a['volume_esd'],
                        dec, a['volume'] + t * a['volume_esd'],
                        fmt_esd(self.cur_zero, a['zero_esd'], 4)))
        txt = ('%s %s   space group %s (No. %d)%s\n%s   indexed %d/%d included peaks\n%s'
               % (SYS_NAME[sol.sysid], sol.centring, a['sg_name'], a['sg_number'],
                  ('   [supercell x%d of #%d]' % (a['supercell_of'][1], a['supercell_of'][0])
                   if a.get('supercell_of') else ''),
                  cells, nidx, int(inc.sum()), fom))
        self._set_info(txt)

    # ---------------- peak list ----------------
    def _fill_tree(self):
        self.tree.delete(*self.tree.get_children())
        d = self.lam / (2 * np.sin(np.radians(self.tt_all / 2)))
        imax = max(self.i_all.max(), 1e-12)
        for j in range(len(self.tt_all)):
            self.tree.insert('', 'end', iid=str(j), values=(
                CHECK if self.included[j] else NOCHECK, j + 1, '%.4f' % self.tt_all[j],
                '%.4f' % d[j], '%.1f' % (100 * self.i_all[j] / imax), '%.3f' % self.w_all[j],
                '', ''))
        self._update_count()

    def _update_count(self):
        self.npk_var.set('%d of %d peaks included' % (sum(self.included), len(self.included)))

    def _update_tree_columns(self):
        for j in range(len(self.tt_all)):
            k = self.assign[j] if j < len(self.assign) else -1
            hkl, dl = '', ''
            tags = ()
            if k >= 0:
                h = self.lines_hkl[k]
                alts = self._lines_near(j)
                hkl = '%d %d %d' % tuple(h) + (' +%d' % (len(alts) - 1) if len(alts) > 1 else '')
                dl = '%+.4f' % (self.tt_all[j] - self.lines_tt[k])
            if not self.included[j]:
                tags = ('excluded',)
            elif k < 0:
                tags = ('unindexed',)
                hkl = 'not indexed'
            vals = list(self.tree.item(str(j), 'values'))
            vals[0] = CHECK if self.included[j] else NOCHECK
            vals[6], vals[7] = hkl, dl
            self.tree.item(str(j), values=vals, tags=tags)

    def _lines_near(self, j):
        tol = A.NARROW * self.w_all[j] / 2.0
        return np.where(np.abs(self.lines_tt - self.tt_all[j]) <= tol)[0]

    def _on_tree_click(self, event):
        if self.tree.identify_region(event.x, event.y) != 'cell':
            return
        if self.tree.identify_column(event.x) != '#1':
            return
        row = self.tree.identify_row(event.y)
        if row:
            self._toggle(int(row))

    def _toggle_selected(self):
        sel = self.tree.selection()
        if sel:
            self._toggle(int(sel[0]))

    def _toggle(self, j):
        self.included[j] = not self.included[j]
        self._after_inclusion_change()

    def _set_all(self, value):
        self.included = [value] * len(self.included)
        self._after_inclusion_change()

    def _exclude_unindexed(self):
        for j in range(len(self.included)):
            if self.included[j] and self.assign[j] < 0:
                self.included[j] = False
        self._after_inclusion_change()

    def _after_inclusion_change(self):
        if self.cur is not None:
            self._compute_lines()
            self._show_info()
        self._update_tree_columns()
        self._update_count()
        self._redraw()
        if self.sel_peak is not None:
            self._highlight()

    def _on_tree_select(self, event=None):
        if self._syncing:
            return
        sel = self.tree.selection()
        if not sel:
            return
        self.sel_peak = int(sel[0])
        self.sel_tick = None
        self._highlight()

    def _select_peak_in_tree(self, j):
        self._syncing = True
        try:
            self.tree.selection_set(str(j))
            self.tree.see(str(j))
        finally:
            self._syncing = False
        self.sel_peak = j

    # ======================================================================
    #  Plot
    # ======================================================================
    def _redraw(self):
        ax, ax2 = self.ax, self.ax2
        xl = ax.get_xlim() if getattr(self, '_drawn', False) else None
        ax.clear()
        ax2.clear()
        self.hl_artists = []
        tt, w, inten = self.tt_all, self.w_all, self.i_all
        imax = max(inten.max(), 1e-12)
        h = 100.0 * inten / imax
        x0 = max(0.0, float(np.min(tt - 4 * w)))
        x1 = float(np.max(tt + 4 * w))
        x = np.linspace(x0, x1, max(4000, int((x1 - x0) / (0.05 * w.min())) if w.min() > 0 else 4000))
        x = x if len(x) <= 40000 else np.linspace(x0, x1, 40000)
        inc = np.array(self.included)
        total = np.zeros_like(x)
        for j in range(len(tt)):
            y = _lorentz(x, tt[j], w[j], h[j])
            if inc[j]:
                total += y
                col = '#2e86c1' if self.assign[j] >= 0 else '#c0392b'
                ax.plot(x, y, color=col, lw=0.8, alpha=0.8)
            else:
                ax.plot(x, y, color='#9a9a9a', lw=0.8, ls='--', alpha=0.8)
        ax.plot(x, total, color='black', lw=1.2, label='input lines (Lorentzians, FWHM = W)')
        self._env = (x, total)
        ax.plot([], [], color='#2e86c1', lw=0.8, label='indexed')
        ax.plot([], [], color='#c0392b', lw=0.8, label='not indexed')
        ax.plot([], [], color='#9a9a9a', lw=0.8, ls='--', label='excluded')
        ax.set_ylabel('intensity')
        ax.set_ylim(0, max(total.max(), h.max()) * 1.3)
        ax.legend(loc='upper right', fontsize=8)
        ax.tick_params(labelbottom=False)
        # calculated reflections
        if len(self.lines_tt):
            assigned = np.zeros(len(self.lines_tt), bool)
            for k in self.peak_of_line:
                assigned[k] = True
            sel = (self.lines_tt >= x0) & (self.lines_tt <= x1)
            ax2.vlines(self.lines_tt[sel & ~assigned], 0.0, 0.55, color='#7f8c8d', lw=1.0)
            ax2.vlines(self.lines_tt[sel & assigned], 0.0, 1.0, color='#1e8449', lw=1.4)
        ax2.set_ylim(0, 1.6)
        ax2.set_yticks([])
        ax2.set_xlabel('2θ (deg)')
        ax2.set_ylabel('hkl', rotation=0, labelpad=14)
        if self.cur is not None:
            sol = self.cells[self.cur]
            c = self.cur_cell
            ax.set_title('#%d  %s %s   a=%.4f b=%.4f c=%.4f  α=%.2f β=%.2f γ=%.2f%s'
                         % (self.cur + 1, SYS_NAME[sol.sysid], sol.centring, *c,
                            '   (edited)' if self.edited else ''), fontsize=10)
        ax.set_xlim(xl if xl else (x0, x1))
        self._drawn = True
        self.fig.subplots_adjust(left=0.07, right=0.98, top=0.94, bottom=0.08)
        self.canvas.draw_idle()

    def _clear_highlight(self):
        for art in self.hl_artists:
            try:
                art.remove()
            except Exception:
                pass
        self.hl_artists = []

    def _highlight(self):
        self._clear_highlight()
        ax, ax2 = self.ax, self.ax2
        tt, w, inten = self.tt_all, self.w_all, self.i_all
        imax = max(inten.max(), 1e-12)
        msg = ''
        if self.sel_peak is not None:
            j = self.sel_peak
            hj = 100.0 * inten[j] / imax
            xs = np.linspace(tt[j] - 4 * w[j], tt[j] + 4 * w[j], 300)
            self.hl_artists.append(ax.fill_between(xs, _lorentz(xs, tt[j], w[j], hj),
                                                   color='orange', alpha=0.55))
            self.hl_artists.append(ax.axvline(tt[j], color='orange', lw=1.0, ls=':'))
            self.hl_artists.append(ax2.axvline(tt[j], color='orange', lw=1.0, ls=':'))
            near = self._lines_near(j) if len(self.lines_tt) else []
            k = self.assign[j]
            for m in near:
                col = 'red' if m == k else '#e67e22'
                self.hl_artists.append(ax2.vlines([self.lines_tt[m]], 0, 1.0, color=col, lw=3))
            if k >= 0:
                lab = ' / '.join('%d %d %d' % tuple(self.lines_hkl[m]) for m in near) or \
                    '%d %d %d' % tuple(self.lines_hkl[k])
                self.hl_artists.append(ax2.text(self.lines_tt[k], 1.08, lab, ha='center',
                                                va='bottom', fontsize=9, color='red'))
                ytop = max(hj, float(np.interp(tt[j], *self._env)))
                self.hl_artists.append(ax.annotate(
                    lab, (tt[j], ytop), xytext=(0, 14), textcoords='offset points',
                    ha='center', va='bottom', fontsize=9, color='#a04000',
                    bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='orange', alpha=0.9),
                    arrowprops=dict(arrowstyle='-', color='orange')))
                msg = ('peak %d: 2θ = %.4f, hkl %s, 2θ calc = %.4f, Δ = %+.4f'
                       % (j + 1, tt[j], lab, self.lines_tt[k], tt[j] - self.lines_tt[k]))
            else:
                if len(self.lines_tt):
                    m = int(np.argmin(np.abs(self.lines_tt - tt[j])))
                    self.hl_artists.append(ax2.vlines([self.lines_tt[m]], 0, 0.55,
                                                      color='#e67e22', lw=2.5))
                    msg = ('peak %d: 2θ = %.4f NOT INDEXED - nearest reflection %d %d %d '
                           'at %.4f (Δ = %+.4f)' % (j + 1, tt[j], *self.lines_hkl[m],
                                                         self.lines_tt[m],
                                                         tt[j] - self.lines_tt[m]))
                else:
                    msg = 'peak %d: 2θ = %.4f' % (j + 1, tt[j])
            if not self.included[j]:
                msg += '   (excluded)'
        if self.sel_tick is not None and len(self.lines_tt):
            m = self.sel_tick
            self.hl_artists.append(ax2.vlines([self.lines_tt[m]], 0, 1.0, color='red', lw=3))
            self.hl_artists.append(ax2.text(self.lines_tt[m], 1.08,
                                            '%d %d %d' % tuple(self.lines_hkl[m]),
                                            ha='center', va='bottom', fontsize=9, color='red'))
            self.hl_artists.append(ax.axvline(self.lines_tt[m], color='red', lw=0.8, ls=':'))
            msg = ('reflection %d %d %d at 2θ = %.4f - no input peak assigned'
                   % (*self.lines_hkl[m], self.lines_tt[m]))
        if msg:
            self.status.set(msg)
        self.canvas.draw_idle()

    def _on_plot_click(self, event):
        if self.toolbar.mode or event.xdata is None or event.button != 1:
            return
        x = event.xdata
        x0, x1 = self.ax.get_xlim()
        span = abs(x1 - x0)
        if event.inaxes is self.ax:
            d = np.abs(self.tt_all - x)
            j = int(np.argmin(d))
            if d[j] <= max(0.03 * span, 2 * self.w_all[j]):
                self.sel_tick = None
                self._select_peak_in_tree(j)
                self._highlight()
        elif event.inaxes is self.ax2 and len(self.lines_tt):
            d = np.abs(self.lines_tt - x)
            m = int(np.argmin(d))
            if d[m] > 0.02 * span:
                return
            j = self.peak_of_line.get(m)
            if j is not None:
                self.sel_tick = None
                self._select_peak_in_tree(j)
            else:
                self.sel_peak = None
                self._syncing = True
                self.tree.selection_remove(self.tree.selection())
                self._syncing = False
                self.sel_tick = m
            self._highlight()

    # ======================================================================
    #  Search setup <-> input object
    # ======================================================================
    def _set_entry(self, e, value):
        st = str(e.cget('state'))
        e.configure(state='normal')
        e.delete(0, 'end')
        e.insert(0, value)
        e.configure(state=st)

    def _fill_setup(self, inp):
        if inp.blackbox:
            mi = 4 if inp.blackbox_grid else 3
        else:
            mi = {0: 0, 1: 1, 2: 2}[inp.ngrid]
        self.mode_combo.current(mi)
        for sid, v in self.sys_vars.items():
            v.set(sid in inp.systems)
        vals = dict(wavelength='%g' % inp.wavelength, zero='%g' % inp.zero,
                    w='%g' % inp.w, nind=str(inp.nind), rmin='%g' % inp.rmin,
                    rmax='%g' % (-inp.rmax if inp.rmax_dynamic else inp.rmax),
                    rmaxref='%g' % inp.rmaxref,
                    ntests='%d' % round(-inp.ntests if inp.ntests_scaled else
                                        (inp.ntests or 100000)),
                    nruns=str(inp.nruns), spar='%g' % inp.spar, sang='%g' % inp.sang,
                    tlimit='%g' % self.res.opts.time_limit)
        for k, e in self.par.items():
            self._set_entry(e, vals[k])
        if inp.limits is not None:
            L = inp.limits
            lims = dict(a=(L[0], L[1]), b=(L[2], L[3]), c=(L[4], L[5]),
                        alpha=(L[6], L[7]), beta=(L[8], L[9]), gamma=(L[10], L[11]))
        elif inp.blackbox:
            d1 = self.file_inp.wavelength / (2 * math.sin(math.radians(inp.tth[0] / 2)))
            pmax = round(min(30.0, 3.1 * (d1 + 0.04)), 2)
            lims = dict(a=(2.0, pmax), b=(2.0, pmax), c=(2.0, pmax), alpha=(60.0, 120.0),
                        beta=(90.0, 120.0), gamma=(60.0, 120.0))
        else:
            lims = dict(a=(inp.pmin, inp.pmax), b=(inp.pmin, inp.pmax),
                        c=(inp.pmin, inp.pmax), alpha=(60.0, 120.0), beta=(90.0, 120.0),
                        gamma=(60.0, 120.0))
        vmin, vmax = (inp.vmin, inp.vmax) if not inp.blackbox else (8.0, 4000.0)
        lims['V'] = (vmin, vmax)
        for k, (lo, hi) in lims.items():
            self._set_entry(self.lim[k][0], '%g' % lo)
            self._set_entry(self.lim[k][1], '%g' % hi)
        self._update_states()

    def _update_states(self):
        mi = self.mode_combo.current()
        _, ngrid, bb, _ = MODES[mi]
        manual = not bb
        for k in ('ntests', 'nruns'):
            self.par[k].configure(state='normal' if manual and ngrid in (0, 2) else 'disabled')
        for k in ('spar', 'sang'):
            self.par[k].configure(state='normal' if (ngrid in (1, 2)) or
                                  MODES[mi][3] else 'disabled')
        for e1, e2 in self.lim.values():
            e1.configure(state='normal' if manual else 'disabled')
            e2.configure(state='normal' if manual else 'disabled')

    def _limits_from_cell(self):
        from tkinter import messagebox
        if self.cur is None:
            return
        try:
            pct = float(self.lim_pct.get()) / 100.0
            deg = float(self.lim_deg.get())
        except ValueError:
            messagebox.showerror('Limits', 'Please enter numbers for the margins.')
            return
        c = self.cur_cell
        s = self.cur_sys
        if self.mode_combo.current() >= 3:
            self.mode_combo.current(0)
        for sid, v in self.sys_vars.items():
            v.set(sid == s)
        self._update_states()
        for i, nm in enumerate(['a', 'b', 'c']):
            self._set_entry(self.lim[nm][0], '%.4f' % (c[i] * (1 - pct)))
            self._set_entry(self.lim[nm][1], '%.4f' % (c[i] * (1 + pct)))
        for i, nm in enumerate(['alpha', 'beta', 'gamma'], start=3):
            free = (s == K.TRICLINIC) or (s == K.MONOCLINIC and nm == 'beta')
            lo, hi = (c[i] - deg, c[i] + deg) if free else (c[i], c[i])
            self._set_entry(self.lim[nm][0], '%.3f' % lo)
            self._set_entry(self.lim[nm][1], '%.3f' % hi)
        v = C.volume(c)
        f = (1 + pct) ** 3 * 1.02
        self._set_entry(self.lim['V'][0], '%.2f' % (v / f))
        self._set_entry(self.lim['V'][1], '%.2f' % (v * f))
        self.nb.select(1)
        self.status.set('Search limits set around cell #%d (%s); press Run.'
                        % (self.cur + 1, SYS_NAME[s]))

    def _build_input(self):
        """New McMailleInput from the interface (raises ValueError)."""
        def num(key, typ=float):
            txt = self.par[key].get().strip()
            try:
                return typ(float(txt)) if typ is int else typ(txt)
            except ValueError:
                raise ValueError('invalid value for %s: %r' % (key, txt))
        base = self.file_inp
        name, ngrid, bb, bbgrid = MODES[self.mode_combo.current()]
        systems = [sid for sid, _ in SYS_LABELS if self.sys_vars[sid].get()]
        if not systems:
            raise ValueError('select at least one crystal system')
        lam = num('wavelength')
        zero = num('zero')
        w = num('w')
        if lam <= 0 or w == 0:
            raise ValueError('the wavelength and W must be non zero')
        inc = [j for j, f in enumerate(self.included) if f]
        if bb and len(inc) > 20:
            inc = inc[:20]
        tth = inputfile.peaks_to_tth(base, [base.raw_pos[j] for j in inc], lam, zero,
                                     base.given_as_d)
        if w > 0:
            wid = [w] * len(inc)
        else:
            wid = [base.raw_width[j] * (-w) for j in inc]
        nind = num('nind', int)
        if len(inc) < 3:
            raise ValueError('at least 3 peaks must be included')
        if nind >= len(inc) - 1:
            raise ValueError('Nind must be smaller than the number of included peaks - 1')
        rmax = num('rmax')
        ntests = num('ntests')
        lims = []
        for key in ('a', 'b', 'c', 'alpha', 'beta', 'gamma'):
            lo, hi = (float(e.get()) for e in self.lim[key])
            if lo > hi:
                raise ValueError('%s: min > max' % key)
            lims += [lo, hi]
        vmin, vmax = (float(e.get()) for e in self.lim['V'])
        if not bb:
            if min(lims[:6]) <= 0:
                raise ValueError('cell lengths must be positive')
            if vmin >= vmax:
                raise ValueError('Vmin must be smaller than Vmax')
        inp = dataclasses.replace(
            base, wavelength=lam, zero=zero, ngrid=ngrid, blackbox=bb,
            blackbox_grid=bbgrid, no_triclinic=K.TRICLINIC not in systems,
            systems=systems, w=w, nind=nind, rmin=num('rmin'), rmax=abs(rmax),
            rmax_dynamic=rmax < 0, rmaxref=num('rmaxref'),
            ntests=abs(ntests), ntests_scaled=ntests < 0, nruns=max(1, num('nruns', int)),
            spar=num('spar'), sang=num('sang'), pmin=-1.0, pmax=0.0, limits=lims,
            vmin=vmin, vmax=vmax, tth=tth, intensity=[base.raw_intensity[j] for j in inc],
            width=wid, warnings=[])
        if (not bb and ngrid in (1, 2)) or bbgrid:
            inputfile.check_grid_steps(inp.spar, inp.sang, 1 if bb else ngrid)
        if not bb and ngrid in (0, 2):
            inputfile.check_mc_tests(ntests, num('nruns'), ngrid)
        return inp, inc

    # ======================================================================
    #  Run / stop / save / report
    # ======================================================================
    def _on_run(self):
        from tkinter import messagebox
        if self.worker is not None and self.worker.is_alive():
            return
        try:
            inp, inc = self._build_input()
        except (ValueError, inputfile.InputError) as e:
            messagebox.showerror('Search setup', str(e))
            return
        try:
            tl = float(self.par['tlimit'].get())
        except ValueError:
            tl = 0.0
        opts = dataclasses.replace(self.res.opts, time_limit=max(0.0, tl))
        self.run_no += 1
        stem = '%s_run%d' % (self.stem, self.run_no)
        self.searcher_box = []
        self._log('=' * 70)
        self._log('Run %d: %d peaks, systems: %s' % (
            self.run_no, len(inc), ', '.join(SYS_NAME[s] for s in inp.systems)))
        self.btn_run.configure(state='disabled')
        self.btn_stop.configure(state='normal')
        self.prog.start(12)
        self.status.set('running...')
        self.nb.select(2)

        def work():
            try:
                from .cli import run_job, write_outputs
                res = run_job(inp, opts, refine_zero=self.refine_zero, top=self.top,
                              on_message=lambda kind, txt: self.msgq.put((kind, txt)),
                              searcher_box=self.searcher_box)
                write_outputs(res, stem)
                self.msgq.put(('done', res))
            except Exception:
                self.msgq.put(('error', traceback.format_exc()))
        self.worker = threading.Thread(target=work, daemon=True)
        self.worker.start()

    def _on_stop(self):
        if self.worker is not None and self.worker.is_alive() and self.searcher_box:
            self.searcher_box[0].request_stop()
            self.status.set('stopping...')

    def _poll(self):
        from tkinter import messagebox
        try:
            while True:
                kind, payload = self.msgq.get_nowait()
                if kind == 'line':
                    self._log(payload)
                elif kind == 'progress':
                    self.status.set(payload)
                elif kind == 'done':
                    self._run_finished(payload)
                elif kind == 'error':
                    self._run_ended()
                    self._log(payload)
                    messagebox.showerror('Run failed', payload.strip().split('\n')[-1])
        except queue.Empty:
            pass
        self.root.after(100, self._poll)

    def _run_ended(self):
        self.prog.stop()
        self.btn_run.configure(state='normal')
        self.btn_stop.configure(state='disabled')

    def _run_finished(self, res):
        self._run_ended()
        self.sel_peak = None
        self.sel_tick = None
        self._drawn = False
        self._load_result(res)
        n = len(self.cells)
        msg = ('Run %d finished in %.1f s: %d cell(s)%s.  Files: %s'
               % (self.run_no, res.elapsed, n,
                  ('' if not n else ', best %s %s V=%.1f' % (
                      SYS_NAME[self.cells[0].sysid], self.cells[0].centring,
                      self.cells[0].analysis['volume'])),
                  ', '.join(os.path.basename(f) for f in res.files)))
        self._log(msg)
        self.status.set(msg)
        self.nb.select(0)

    def _on_save(self):
        from tkinter import filedialog, messagebox
        try:
            inp, inc = self._build_input()
        except (ValueError, inputfile.InputError) as e:
            messagebox.showerror('Search setup', str(e))
            return
        path = filedialog.asksaveasfilename(
            defaultextension='.dat', filetypes=[('McMaille input', '*.dat'), ('All', '*')],
            initialdir=os.path.dirname(self.stem),
            initialfile='%s_new.dat' % os.path.basename(self.stem))
        if path:
            inputfile.write_input(path, inp, include=inc)
            self.status.set('saved %s' % path)

    def _on_report(self):
        tk = self.tk
        path = self.res.files[0] if self.res.files else None
        if not path or not os.path.exists(path):
            return
        top = tk.Toplevel(self.root)
        top.title(os.path.basename(path))
        top.geometry('1000x700')
        txt = tk.Text(top, wrap='none', font=('TkFixedFont', 9))
        sy = self.ttk.Scrollbar(top, orient='vertical', command=txt.yview)
        sx = self.ttk.Scrollbar(top, orient='horizontal', command=txt.xview)
        txt.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        sy.pack(side=tk.RIGHT, fill=tk.Y)
        sx.pack(side=tk.BOTTOM, fill=tk.X)
        txt.pack(fill=tk.BOTH, expand=True)
        with open(path, encoding='utf-8') as f:
            txt.insert('1.0', f.read())
        txt.configure(state='disabled')

    def _on_about(self):
        import webbrowser
        tk, ttk = self.tk, self.ttk
        top = tk.Toplevel(self.root)
        top.title('About pyMcMaille %s' % __version__)
        top.resizable(False, False)
        f = ttk.Frame(top, padding=16)
        f.pack(fill=tk.BOTH, expand=True)

        def link(text, url):
            lab = ttk.Label(f, text=text, foreground='#1a5fb4', cursor='hand2')
            lab.bind('<Button-1>', lambda e: webbrowser.open(url))
            lab.pack(anchor='w', pady=(0, 10))

        logo = next((im for im in self._icons if im.width() == 64), None)
        if logo is not None:
            ttk.Label(f, image=logo).pack(anchor='w', pady=(0, 8))
        ttk.Label(f, text=FULL_NAME, font=('TkDefaultFont', 13, 'bold')).pack(anchor='w')
        ttk.Label(f, text='Powder pattern indexing by Monte Carlo and grid search'
                  ).pack(anchor='w', pady=(0, 10))
        ttk.Label(f, justify='left', text='Developed by %s\n%s\nOfficial repository:'
                  % (AUTHOR, AFFILIATION)).pack(anchor='w')
        link(REPOSITORY, REPOSITORY)
        ttk.Label(f, justify='left', text=(
            'Based on McMaille 4.00, created by %s (2002-2006).\n'
            'Original program, manual and test files:' % ORIGINAL_AUTHOR)).pack(anchor='w')
        link(ORIGINAL_URL, ORIGINAL_URL)
        ttk.Label(f, justify='left', text=(
            'If this software is useful in your work, please cite:\n'
            '  S. Fanetti, %s,\n    %s\n'
            '  A. Le Bail, "Monte Carlo indexing with McMaille",\n'
            '    Powder Diffraction 19 (2004) 249-254\n\n'
            'Free software under the GNU General Public License,\n'
            'version 3 or later.' % (FULL_NAME, REPOSITORY))).pack(anchor='w')
        ttk.Button(f, text='Close', command=top.destroy).pack(anchor='e', pady=(12, 0))
        top.transient(self.root)

    def _on_close(self):
        if self.searcher_box and self.worker is not None and self.worker.is_alive():
            self.searcher_box[0].request_stop()
        self.root.destroy()
