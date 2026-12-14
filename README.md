# pyMcMaille

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org)
[![numba](https://img.shields.io/badge/accelerated%20with-numba-00A3E0.svg)](https://numba.pydata.org)

pyMcMaille finds the **unit cell of a crystal from the peak positions of its
powder diffraction pattern** (powder pattern indexing), by Monte Carlo and
grid search.

It is a Python rewrite of [McMaille 4.00](http://www.cristal.org/McMaille/)
by Armel Le Bail, built around a faster algorithm. It reads the **same
input files**. It writes a **readable report** and, at the end of the run,
opens an **interactive window** where you compare the cells found with your
pattern, change the peaks, the systems and the limits, and run again.

- **Same input**: your existing McMaille `.dat` files work unchanged, in
  manual mode, black box mode and grid search mode.
- **Faster**: about **38× faster** than the FORTRAN original on the provided
  example (2 cores). On one core it solved noisy black-box test patterns
  that the original either got wrong or did not finish.
- **Better at choosing**: cells are reduced and the Bravais lattice is
  identified. When several cells describe the same lattice, the
  highest-symmetry one is shown first, and supercells are flagged.
- **Readable results**: a report with the refined cells and their esd's,
  figures of merit, the full hkl table and the unindexed peaks.
- **Interactive**: the results window plots the input lines with the
  reflections of each cell found, links every peak to its hkl, and lets you
  edit the setup and rerun without touching the `.dat` file.

> If pyMcMaille is useful in your work, please cite the original method:
> **A. Le Bail, *Powder Diffraction* 19 (2004) 249–254.**

---

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [Input file](#input-file)
- [Output files](#output-files)
- [Results window](#results-window)
- [Command line options](#command-line-options)
- [How it works](#how-it-works)
- [Performance](#performance)
- [Differences from the FORTRAN McMaille](#differences-from-the-fortran-mcmaille)
- [Tests](#tests)
- [License and credits](#license-and-credits)

---

## Installation

```bash
git clone https://github.com/borlongioffei/pyMcMaille.git
cd pyMcMaille
pip install .
```

You need Python ≥ 3.9. The requirements, [numpy](https://numpy.org),
[numba](https://numba.pydata.org) and [matplotlib](https://matplotlib.org),
are installed automatically. The results window also needs tkinter, which
comes with most Python builds (Debian/Ubuntu: `sudo apt install python3-tk`).
numba compiles the search kernels to machine code. The **first run takes about
30 s** to compile them; the compiled code is cached for later runs.

> Without numba the program still runs, but as pure Python it is far too
> slow for real work.

## Quick start

```bash
mcmaille examples/example_of_input      # reads examples/example_of_input.dat
# or, without installing:
python -m mcmaille examples/example_of_input
```

If you give no file name, the program asks for one, as McMaille did. Press
**Ctrl-C** at any time to stop the search: all the output files are still
written.

Excerpt from the report for the example (a monoclinic phase measured at
λ = 0.49499 Å):

```
 RESULT AT A GLANCE
------------------------------------------------------------------------------
  1. monoclinic   P  a=14.473(16) b=5.501(6) c=11.604(13)  al=90 be=112.34(4) ga=90  V=854(2)
     17/19 peaks indexed, M(17)=17.4, F(17)=117.6, Score=30.2
  2. monoclinic   P  a=14.450(17) b=5.490(6) c=11.598(13)  al=90 be=112.42(5) ga=90  V=851(3)
     ...

     #   h   k   l    2th(obs)  2th(calc)    delta     d(obs)    d(calc)   I(rel)  note
     1   1   0   0     2.1147     2.1187   -0.0040    13.4123    13.3867      5.2
     2   2   0   0     4.2370     4.2381   -0.0011     6.6951     6.6934     32.2
     3   2   0   0     4.4602     4.2381    0.2221     6.3603     6.6934      8.4  NOT INDEXED (nearest line shown)
     ...
```

The complete output of this run is in [`examples/output/`](examples/output).

## Input file

The format is that of McMaille 4.00. Lines starting with `!` are comments.

### Black box mode (simplest)

```
My compound                Title
1.54056  0.0  -3           Wavelength, zero point, Ngrid
11.180   345.              2theta (or d) and intensity, one peak per line
12.217  1120.
...
```

| `Ngrid` | what is searched |
|---|---|
| `3` | Monte Carlo on all crystal systems |
| `-3` | same, without triclinic |
| `4` | Monte Carlo on all systems + grid search |

In black box mode the first 20 peaks are used. The search limits are set
automatically from the d spacings of the first lines, as in McMaille.

### Manual mode

```
Sr2Cr2O7                            Title
1.54056 0.0 0                       Wavelength, Zeropoint, Ngrid (0 MC, 1 grid, 2 both)
1 1 1 0 0 0                         Search in: cub  hex(1)/rho(2)  tet  ort  mon  tri
0.16 6                              W (column width, deg), Nind (unindexed peaks allowed)
3. 15. 200. 1500. 0.1 0.2 0.4       Pmin Pmax Vmin Vmax Rmin Rmax Rmaxref
[a- a+ b- b+ c- c+ al- al+ be- be+ ga- ga+]   only if Pmin < 0
[0.02 0.05]                         Spar Sang       (grid search only)
[20000 1]                           Ntests Nruns    (Monte Carlo only)
11.180   345.                       2theta (or d), intensity [, W if W < 0]
...
```

All the McMaille conventions are kept:

- d spacings are recognised from decreasing values;
- a negative `W` means one width per peak (triplets 2θ, I, W);
- a negative `Rmax` lowers Rmax dynamically when too many cells are kept;
- a negative `Ntests` scales the number of tests per crystal system;
- a negative wavelength gives a verbose run;
- `Rmax > 0.5` enables the two-phase mode.

See [`examples/example_of_input.dat`](examples/example_of_input.dat).

## Output files

For an input `NAME.dat`:

| file | content |
|---|---|
| `NAME_report.txt` | The readable report: result at a glance, input summary, search summary, detailed best solutions (refined cell with esd's, zero shift, M(N), F(N), Rp, full hkl table with unindexed peaks), ranked list of all cells, best cell of each crystal system |
| `NAME_cells.csv` | All analysed cells and their figures of merit (spreadsheet friendly) |
| `NAME.ckm` | Cell list in the CHEKCELL format |
| `NAME-new.dat` | Black box mode only: a control file for a further manual run |

Runs started from the results window write the same files with a run
number: `NAME_run2_report.txt`, `NAME_run2_cells.csv`, …

## Results window

When the search ends, a window opens with the results (skip it with
`--no-gui`; it is also skipped when there is no display).

![Results window](docs/results_window.png)

- **Plot**: every input line is drawn as a Lorentzian with its width W as
  FWHM and its intensity as height. The black curve is their sum. Indexed
  peaks are blue, unindexed peaks red, excluded peaks dashed grey. The panel
  below shows the reflections calculated for the selected cell: green ticks
  are assigned to a peak, grey ticks are not. The matplotlib toolbar zooms
  and pans.
- **Cell selector**: a drop-down list with the first 10 different cells,
  best first. Choosing one redraws its reflections and fills in the peak
  list and the cell details (space group, M(N), F(N), Rp).
- **Peak list**: click the ☑/☐ box (or press Space) to include or exclude a
  peak. Selecting a peak highlights it in the plot with its reflection(s)
  and hkl. Clicking a peak or a reflection in the plot selects the matching
  row; a reflection with no peak is labelled in the status bar.
  *Exclude unindexed* drops every peak that the selected cell does not
  index.
- **Cell parameters**: edit the free parameters of the selected cell (and
  the zero shift), then press *Apply* to recalculate the reflections, the
  assignment and Rp. *Use as search limits* sets up a narrow search around
  the cell (± % on lengths, ± degrees on free angles).
- **Search setup** tab: the mode (Monte Carlo, grid, both, black box), the
  crystal systems to search (tick boxes), the wavelength, zero point, W,
  Nind, Rmin, Rmax, Rmaxref, Ntests, Nruns, Spar, Sang, a time limit, and
  the min/max of a, b, c, α, β, γ and V.
- **Run** starts a new search with these values and the included peaks.
  The search runs in the background, its log appears in the *Log* tab, and
  **Stop** ends it within a fraction of a second, keeping the cells found
  so far. *Save .dat* writes the current setup as a McMaille input file,
  with the excluded peaks commented out. *Show report* opens the report of
  the last run.

The window needs **tkinter** and **matplotlib**. matplotlib is installed with
pyMcMaille. tkinter ships with most Python builds; on Debian/Ubuntu install it
with `sudo apt install python3-tk`.

## Command line options

| option | meaning |
|---|---|
| `-t N`, `--threads N` | number of threads (default: all cores) |
| `--seed S` | random seed, for reproducible runs with a given number of threads |
| `--top N` | number of best cells detailed in the report (default 3) |
| `--no-gui` | do not open the results window at the end |
| `--time-limit SEC` | stop the searches after SEC seconds and write the results |
| `--nsol-stop N` | stop a run when the same cell has been found more than N times (McMaille behaviour; default 5; `0` = never stop early) |
| `--refine {lsq,mc}` | refinement of promising cells: `lsq` = least squares (default, fast); `mc` = the original Monte Carlo refinement |
| `--refine-margin M` | also refine proposals that index up to M peaks fewer than N − Nind (default 1 cubic/hexagonal/tetragonal, 2 orthorhombic, 3 monoclinic, 5 triclinic) |
| `--hkl {box,files}` | reflection lists: generated for the search box (default), or the original `*.hkl` files (`--hkl-dir DIR`) |
| `--chains N` | number of parallel Monte Carlo chains (default 4 per thread) |
| `--no-zero` | do not refine a zero shift in the final refinement |
| `-o DIR` | output directory |
| `-q` | quiet |

## How it works

The search follows McMaille. Random single-parameter moves explore the cell
parameters inside the chosen limits. Every proposal that indexes at least
N − Nind peaks is refined. A refined cell is kept when Rp < Rmax,
Rp(indexed peaks) < 0.15 and at most Nind peaks are unindexed. What changed
is how each step is computed.

<details>
<summary><b>The optimisations in detail</b></summary>

1. **Cost function in Q = 1/d² space.** Q is linear in a compact reciprocal
   metric (1 to 6 numbers), so Q = X·g with a precomputed design matrix.
   Trigonometry is needed only for the few reflections that fall inside an
   observed peak window. A lookup table over Q finds that window in O(1).
   The values are identical to McMaille's CALCUL1, which the tests check.
2. **Least-squares refinement.** McMaille refines each promising proposal
   by 200–5000 random perturbations. pyMcMaille instead iterates
   *assign → linear least squares on the metric → re-assign*, which
   converges in a few steps, then adds a short random polish. Because this
   is cheap, proposals indexing a few peaks fewer are refined too, which
   widens the basin of attraction.
3. **Box-adapted reflection lists.** The lists contain only the reflections
   that can fall below the d cut-off for at least one cell of the search
   box, one per line position. For the example this means 42 reflections
   instead of 380, with identical results.
4. **Volume-aware proposals.** For cell lengths, the volume window gives the
   admissible interval directly, so no draw is wasted. The cubic search
   uses a golden-ratio sequence, which covers the range without gaps.
5. **Parallel Markov chains** run on all cores (numba `prange`).
6. **Post-processing.**
   - Supercells are reduced, and the Bravais lattice is detected using all
     equivalent indices of each line, including R centring of hexagonal
     cells.
   - Cells are put in standard settings: reduced monoclinic, C-centred
     monoclinic and orthorhombic, and Niggli-type triclinic.
   - Duplicates are recognised whatever their setting.
   - Equivalent descriptions are grouped, and the highest-symmetry one is
     shown first. This covers the same lattice described in another crystal
     system, and different lattices that predict the same line positions
     (such as cubic P and tetragonal P with a/√2).
7. **Final refinement** of the cell and a zero shift on 2θ (Gauss–Newton),
   with estimated standard deviations.
8. **Figures of merit.** de Wolff M(N) and Smith–Snyder F(N) are computed on
   distinct lines, taking the lattice absences into account. Cells are
   ranked by McMaille's Rp-based McM20, with the number of lines counted
   exactly for each lattice; the original McM20 is also given in the CSV
   file.

</details>

## Performance

Measured on a 2-core machine against FORTRAN McMaille 4.00 compiled with
`gfortran -O2`. Details are in [`BENCHMARKS.md`](BENCHMARKS.md).

**Provided example** (monoclinic, 19 peaks), with early stopping disabled so
that both programs do the same amount of work:

| program | trials per second |
|---|---|
| FORTRAN McMaille 4.00 (1 core) | 5 900 |
| pyMcMaille, original refinement and `.hkl` lists (1 thread) | 9 900 |
| pyMcMaille, defaults (2 threads) | **227 000** |

With default settings the example runs in about 1 s and finds the same cell
as the FORTRAN program.

**Black box mode on synthetic patterns**: 10 cells covering every crystal
system except triclinic and the common lattice types, with 0.01° noise and
2 impurity peaks each. pyMcMaille found the right crystal system and
lattice type in all 10 cases, in 8–68 s each on one core. On the three
patterns run with both programs, the FORTRAN version:

- described the cubic F lattice as rhombohedral;
- identified the cubic P lattice as I;
- did not finish the hexagonal case in 20 minutes.

To make your own test patterns:

```bash
python examples/make_synthetic.py test.dat --cell 6.214 9.817 7.406 90 90 90 \
       --centring C --noise 0.01 --impurities 2
mcmaille test
```

## Differences from the FORTRAN McMaille

- **Rp < Rmin in black box mode**: such a cell ends the searches of the same
  system and of the lower-symmetry systems only. The rhombohedral search
  therefore still runs after a hexagonal hit. Manual modes keep the original
  rule (stop everything).
- **Output files**: the `.imp`, `.mcm` and `.prf` files are replaced by the
  report, the CSV table and the results window.
- **Stopping**: the `K` key is replaced by Ctrl-C.
- **Stored cells**: the limit is raised from 10 000 to 50 000.
- **Random numbers**: they differ from the FORTRAN program, so individual
  runs differ. Use `--seed` for reproducible runs.

## Tests

```bash
pip install pytest
python -m pytest tests
```

## License and credits

pyMcMaille is free software: you can redistribute it and/or modify it under
the terms of the **GNU General Public License, version 3** or (at your
option) any later version. See [`LICENSE`](LICENSE).

- **Original program**: McMaille 4.00, © 2002–2006 Armel Le Bail
  ([cristal.org](http://www.cristal.org/McMaille/)). It was released under
  "the GNU General Public License as published by the Free Software
  Foundation" with no version number. By section 9 of GPL v2, the licensee
  may then choose any FSF version, and this derived work uses GPL v3 or
  later. The original copyright notice is kept in every source file.
- **Reference**: A. Le Bail, *Powder Diffraction* **19** (2004) 249–254.
- **Comparison of indexing programs**: J. Bergmann, A. Le Bail, R. Shirley
  and V. Zlokazov, *Z. Kristallogr.* **219** (2004) 783–790.
