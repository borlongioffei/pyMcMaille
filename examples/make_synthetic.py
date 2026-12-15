# SPDX-License-Identifier: GPL-3.0-or-later
# pyMcMaille (McMaille 5.0) by Samuele Fanetti -- https://github.com/borlongioffei/pyMcMaille
# GNU GPL v3 or later, see the LICENSE file.
"""Write a synthetic McMaille black-box .dat file from a known cell.

Example (orthorhombic C, Cu Ka1, 20 lines, 0.01 deg noise, 2 impurities)::

    python examples/make_synthetic.py test.dat --cell 6.214 9.817 7.406 90 90 90 \
        --centring C --noise 0.01 --impurities 2
    mcmaille test
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mcmaille import crystal as C            # noqa: E402
from mcmaille import kernels as K            # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('out')
    p.add_argument('--cell', nargs=6, type=float, required=True,
                   metavar=('a', 'b', 'c', 'alpha', 'beta', 'gamma'))
    p.add_argument('--centring', default='P', choices=list('PABCIFR'))
    p.add_argument('--wavelength', type=float, default=1.54056)
    p.add_argument('--lines', type=int, default=20)
    p.add_argument('--noise', type=float, default=0.0, help='sigma of 2theta noise (deg)')
    p.add_argument('--impurities', type=int, default=0, help='number of random extra peaks')
    p.add_argument('--seed', type=int, default=1)
    a = p.parse_args()
    rng = np.random.default_rng(a.seed)
    cell = np.array(a.cell)
    q, hkl = C.complete_lines(K.TRICLINIC, cell, 4.0 / a.wavelength ** 2 * 0.98, a.centring)
    tt = C.two_theta(q, a.wavelength)
    tt = np.unique(np.round(tt[np.isfinite(tt)], 4))[:a.lines]
    tt = tt + rng.normal(0.0, a.noise, len(tt)) if a.noise > 0 else tt
    inten = rng.uniform(5, 100, len(tt))
    if a.impurities:
        extra = rng.uniform(tt[0] * 1.05, tt[-1], a.impurities)
        tt = np.concatenate([tt, extra])
        inten = np.concatenate([inten, rng.uniform(3, 15, a.impurities)])
    order = np.argsort(tt)
    with open(a.out, 'w') as f:
        f.write('synthetic %s %s\n' % (a.centring, ' '.join('%g' % x for x in cell)))
        f.write('%.5f 0.0 -3\n' % a.wavelength)
        for i in order:
            f.write('%10.4f %8.2f\n' % (tt[i], inten[i]))
    print('%s: %d peaks' % (a.out, len(tt)))


if __name__ == '__main__':
    main()
