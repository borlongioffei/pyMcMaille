# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
# Licensed under the GNU GPL v3 or later; see the LICENSE file.
"""--auto: two-pass search with W, Nind and Rmax derived from the data.

Pass 1 runs with the parameters of the input file, made permissive
(Rmin = -1, Rmax >= 0.35), so that the correct cell is neither lost nor
cut short.  On the best cell of pass 1 the program measures the precision
of the peak positions (sigma) and the zero shift, and then sets, following
README.md ("Choosing W, Nind, Rmin, Rmax and Rmaxref"):

    W     = 16 sigma_eff  (m = 0.10)
            sigma_eff = sqrt(sigma^2 + 1.25^2 max(0, zero^2 - sigma_zero^2))
    Nind  = peaks unindexed at that W + 1   (never less than in the input)
    Rmax  = f_u + (1 - f_u) 1.6 sigma_eff / W + 0.15,  between 0.20 and 0.45
    Rmin  = -1,   Nruns >= 3

Pass 2 searches again with these values, and the two best cells are
compared.
"""
import dataclasses

import numpy as np

from . import analysis as A
from . import crystal as C
from . import kernels as K

W_OVER_SIGMA = 16.0      # correct cell: m = 1.6 sigma / W = 0.10 (README)
RMAX_MARGIN = 0.15       # Rmax = predicted Rp of the correct cell + margin
RMAX_MIN = 0.20
RMAX_CAP = 0.45          # stay below 0.5, which would switch on the two-phase mode
PASS1_RMAX = 0.35
MIN_RUNS = 3
SCALE_LIMITS = (0.25, 4.0)   # W of pass 2 between W/4 and 4 W of pass 1


def first_pass_input(inp):
    """The input of pass 1: the file's parameters, never stopping early and
    keeping cells up to Rp = 0.35."""
    return dataclasses.replace(inp, rmin=-1.0, rmax=max(inp.rmax, PASS1_RMAX),
                               rmax_dynamic=False, warnings=[])


def measure(prob, sol):
    """Precision of the peak positions and zero shift, measured on a cell.

    The residuals (2theta_obs + zero - 2theta_calc) of the peaks indexed
    within +-W/2 give sigma: residuals beyond 3 sigma (extra peaks falling by
    chance near a calculated line) are rejected, and sigma is the rms of the
    others with the degrees of freedom of the fit (n - p).  Also returns,
    for every peak, the distance to the nearest calculated line as the search
    sees it (no zero correction)."""
    a = sol.analysis
    cell = np.asarray(a['cell'], dtype=float)
    z = float(a['zero']) if a.get('zero_refined') else 0.0
    zesd = float(a.get('zero_esd', 0.0)) if a.get('zero_refined') else 0.0
    q, _ = C.complete_lines(sol.sysid, cell, prob.qcut * 1.05, sol.centring)
    tt = C.two_theta(q, prob.lam)
    tt = np.sort(tt[np.isfinite(tt)])
    asg = A.greedy_assign(tt, prob.tto + z, prob.w2)
    J = np.where(asg >= 0)[0]
    if len(J) < 3:
        return None
    r = prob.tto[J] + z - tt[asg[J]]
    rms = float(np.sqrt(np.mean(r ** 2)))
    # outliers (extra peaks falling by chance near a line) are rejected at
    # 3 sigma, starting from the median absolute deviation; sigma is then the
    # rms of the kept residuals with the degrees of freedom of the fit
    p = K.nparams(sol.sysid) + (1 if a.get('zero_refined') else 0)
    sig = 1.4826 * float(np.median(np.abs(r - np.median(r))))
    keep = np.ones(len(r), dtype=bool)
    for _ in range(3):
        keep = np.abs(r) <= max(3.0 * sig, 1e-6)
        dof = int(keep.sum()) - p
        if dof < 1:
            keep[:] = True
            dof = max(len(r) - p, 1)
        sig = float(np.sqrt(np.sum(r[keep] ** 2) / dof))
    sigma = sig
    dmin = np.array([np.min(np.abs(tt - t)) for t in prob.tto])
    return dict(sigma=sigma, rms=rms, zero=z, zero_esd=zesd,
                sigma_eff=float(np.sqrt(sigma ** 2 + 1.25 ** 2 * max(0.0, z ** 2 - zesd ** 2))),
                n_used=int(len(J)),
                n_rejected=int((~keep).sum()), dmin=dmin)


def second_pass_input(inp, prob, meas):
    """The input of pass 2 and a dictionary describing how it was derived.
    `inp` is the input as read from the file."""
    s = meas['sigma_eff']
    w1 = np.asarray(prob.width, dtype=float)          # widths of pass 1 (deg)
    med1 = float(np.median(w1))
    scale = W_OVER_SIGMA * s / med1 if s > 0 else SCALE_LIMITS[1]
    clipped = not (SCALE_LIMITS[0] <= scale <= SCALE_LIMITS[1])
    scale = min(max(scale, SCALE_LIMITS[0]), SCALE_LIMITS[1])
    w2 = w1 * scale
    unind = meas['dmin'] > w2 / 2
    iobs = np.asarray(prob.iobs, dtype=float)
    f_u = float(iobs[unind].sum() / iobs.sum())
    n_un = int(unind.sum())
    n = len(w1)
    nind = max(inp.nind, n_un + 1)
    nind_capped = nind > n - 2
    nind = min(nind, n - 2)
    wmed2 = float(np.median(w2))
    m_pred = 1.6 * s / wmed2
    rp_pred = f_u + (1.0 - f_u) * m_pred
    rmax = min(RMAX_CAP, max(RMAX_MIN, rp_pred + RMAX_MARGIN))
    if inp.w > 0:
        new_w, new_width = wmed2, [wmed2] * len(inp.width)
    else:                              # individual widths: keep their ratios
        new_w, new_width = inp.w * scale, [x * scale for x in inp.width]
    inp2 = dataclasses.replace(inp, w=new_w, width=new_width, nind=nind, rmin=-1.0,
                               rmax=rmax, rmax_dynamic=False,
                               nruns=max(inp.nruns, MIN_RUNS), warnings=[])
    info = dict(w1=med1, w2=wmed2, w_over_sigma1=med1 / s if s > 0 else float('inf'),
                scale=scale, clipped=clipped, individual=inp.w < 0, n_unindexed=n_un,
                unindexed_peaks=[int(j) + 1 for j in np.where(unind)[0]], f_u=f_u,
                nind1=inp.nind, nind=nind, nind_capped=nind_capped, m_pred=m_pred,
                rp_pred=rp_pred, rmax=rmax, nruns=inp2.nruns, sigma=meas['sigma'],
                rms=meas['rms'], zero=meas['zero'], zero_esd=meas['zero_esd'],
                sigma_eff=s, n_used=meas['n_used'], n_rejected=meas['n_rejected'])
    return inp2, info


def same_lattice(s1, s2, rel_len=0.005, rel_vol=0.01):
    """True if two refined cells describe the same lattice (any setting)."""
    if s1 is None or s2 is None:
        return False
    k1 = C.lattice_key(np.asarray(s1.analysis['cell'], dtype=float), s1.centring)
    k2 = C.lattice_key(np.asarray(s2.analysis['cell'], dtype=float), s2.centring)
    return bool(C.same_key(k1, k2, rel_len, rel_vol))


def cell_line(sol):
    if sol is None:
        return 'no cell found'
    a = sol.analysis
    c = a['cell']
    return ('%s %s  a=%.4f b=%.4f c=%.4f  al=%.2f be=%.2f ga=%.2f  V=%.2f  Rp=%.3f  %d/%d  '
            'Score=%.1f' % (C.SYSTEMS[sol.sysid]['name'], sol.centring, c[0], c[1], c[2],
                            c[3], c[4], c[5], a['volume'], a['rp_best'], a['n_indexed'],
                            a['n_peaks'], a['score']))


def summary_lines(info):
    """Lines describing the automatic choice (screen and report)."""
    L = []
    w = L.append
    w('   Pass 1 : parameters of the input file, with Rmin = -1 and Rmax = %.2f'
      % info['rmax1'])
    w('            W = %.4f deg, Nind = %d -> best cell:' % (info['w1'], info['nind1']))
    w('            %s' % info['best1'])
    w('   Measured on that cell (%d peaks within +-W/2%s):'
      % (info['n_used'], ', %d rejected as outliers' % info['n_rejected']
         if info['n_rejected'] else ''))
    signif = abs(info['zero']) > info['zero_esd']
    w('            sigma(2theta) = %.4f deg, zero shift = %+.4f +- %.4f deg%s'
      % (info['sigma'], info['zero'], info['zero_esd'],
         '' if signif else ' (within its uncertainty)'))
    w('            effective sigma for the search = %.4f deg%s'
      % (info['sigma_eff'], ' (zero shift included)' if signif else ''))
    w('   Pass 2 parameters (README: "Choosing W, Nind, Rmin, Rmax and Rmaxref"):')
    w('            W    = %.0f x effective sigma = %.4f deg%s   (pass 1: %.4f deg = %.1f sigma)%s'
      % (W_OVER_SIGMA, info['w2'], ' (median of the individual widths)'
         if info['individual'] else '', info['w1'], info['w_over_sigma1'],
         '  [limited to %.2f-%.0f x the pass-1 W]' % SCALE_LIMITS if info['clipped'] else ''))
    w('            Nind = %d   (%d peak(s) unindexed at this W, %.1f %% of the intensity%s)'
      % (info['nind'], info['n_unindexed'], 100 * info['f_u'],
         ': #' + ' #'.join(str(p) for p in info['unindexed_peaks'])
         if info['unindexed_peaks'] else ''))
    w('            expected Rp of the correct cell = %.3f  ->  Rmax = %.3f, Rmin = -1, '
      'Nruns = %d' % (info['rp_pred'], info['rmax'], info['nruns']))
    w('   Pass 2 : best cell:')
    w('            %s' % info['best2'])
    if info['consistent']:
        w('   Result : both passes give the same lattice.')
    else:
        w('   WARNING: the two passes give different cells. Compare them (pass 1 report:')
        w('            %s) before trusting either.' % info.get('pass1_report', '-'))
    if info['nind_capped']:
        w('   WARNING: more peaks are unindexed than the pattern allows: the pass-1 cell '
          'may be wrong.')
    return L
