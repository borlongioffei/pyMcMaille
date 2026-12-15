# SPDX-License-Identifier: GPL-3.0-or-later
#
# pyMcMaille (McMaille 5.0) -- powder pattern indexing by Monte Carlo and grid search.
# Developed by Samuele Fanetti, LENS -- https://github.com/borlongioffei/pyMcMaille
# Copyright (C) 2002-2006 Armel Le Bail (original FORTRAN McMaille 4.00)
# Copyright (C) 2026 Samuele Fanetti, LENS (Python port and optimisations)
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
# more details.
#
# You should have received a copy of the GNU General Public License along
# with this program.  If not, see <https://www.gnu.org/licenses/>.
"""pyMcMaille (McMaille 5.0): indexing of powder diffraction patterns by
Monte Carlo and grid search.

Developed by Samuele Fanetti (LENS - European Laboratory for Non-Linear
Spectroscopy), https://github.com/borlongioffei/pyMcMaille .
Based on McMaille 4.00 by Armel Le Bail,
https://www.cristal.org/McMaille/McMaille-v4.html ."""

__version__ = '5.0'
__author__ = 'Samuele Fanetti'

NAME = 'pyMcMaille'
FULL_NAME = 'pyMcMaille (McMaille %s)' % __version__
AUTHOR = 'Samuele Fanetti'
AFFILIATION = 'LENS - European Laboratory for Non-Linear Spectroscopy'
REPOSITORY = 'https://github.com/borlongioffei/pyMcMaille'
ORIGINAL_AUTHOR = 'Armel Le Bail'
ORIGINAL_URL = 'https://www.cristal.org/McMaille/McMaille-v4.html'
CITE_SOFTWARE = 'S. Fanetti, pyMcMaille (McMaille %s), %s' % (__version__, REPOSITORY)
CITE_ORIGINAL = ('A. Le Bail, "Monte Carlo indexing with McMaille", '
                 'Powder Diffraction 19 (2004) 249-254')
CREDIT_LINE = '%s by %s - %s' % (FULL_NAME, AUTHOR, REPOSITORY)
