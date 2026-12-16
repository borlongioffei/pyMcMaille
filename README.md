<p align="center">
  <img src="mcmaille/data/icon.svg" alt="pyMcMaille icon: powder diffraction rings around a unit cell" width="140">
</p>

# pyMcMaille

**pyMcMaille (McMaille 5.0)** by **Samuele Fanetti** (LENS – European
Laboratory for Non-Linear Spectroscopy).
Official repository: <https://github.com/borlongioffei/pyMcMaille>

[![Version 5.0](https://img.shields.io/badge/McMaille-5.0-orange.svg)](https://github.com/borlongioffei/pyMcMaille)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org)
[![numba](https://img.shields.io/badge/accelerated%20with-numba-00A3E0.svg)](https://numba.pydata.org)

pyMcMaille finds the **unit cell of a crystal from the peak positions of its
powder diffraction pattern** (powder pattern indexing), by Monte Carlo and
grid search.

pyMcMaille is **McMaille 5.0**, developed by **Samuele Fanetti**: a Python
rewrite of [McMaille 4.00](https://www.cristal.org/McMaille/McMaille-v4.html),
created by **Armel Le Bail**, built around a faster algorithm. It reads the **same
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

> **How to cite.** If pyMcMaille is useful in your work, please cite both
> the software and the original McMaille paper:
>
> - **S. Fanetti, *pyMcMaille (McMaille 5.0)*, https://github.com/borlongioffei/pyMcMaille**
> - **A. Le Bail, "Monte Carlo indexing with McMaille", *Powder Diffraction*
>   19 (2004) 249–254.** A copy is in this repository:
>   [`McMaille.pdf`](McMaille.pdf).
>
> GitHub's *Cite this repository* button (from [`CITATION.cff`](CITATION.cff))
> gives the software reference in APA and BibTeX. McMaille was created by
> Armel Le Bail; original program and documentation:
> <https://www.cristal.org/McMaille/McMaille-v4.html>

---

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [Input file](#input-file)
  - [Examples: Monte Carlo and grid search](#two-complete-examples-monte-carlo-and-grid-search)
  - [What the intensities are used for](#what-the-intensities-are-used-for)
- [Choosing W, Nind, Rmin, Rmax and Rmaxref](#choosing-w-nind-rmin-rmax-and-rmaxref)
  - [Automatic choice: `--auto`](#automatic-choice---auto)
- [Output files](#output-files)
- [Results window](#results-window)
- [Uncertainties of the refined cells](#uncertainties-of-the-refined-cells)
- [Command line options](#command-line-options)
- [How it works](#how-it-works)
- [Performance](#performance)
- [Differences from the FORTRAN McMaille](#differences-from-the-fortran-mcmaille)
- [Tests](#tests)
- [License and credits](#license-and-credits)
- [Development and use at LENS](#development-and-use-at-lens)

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

The program icon, powder diffraction rings around a unit cell, is in
[`mcmaille/data/`](mcmaille/data) as `icon.svg`, as PNG files from
`icon_16.png` to `icon_256.png`, and as `icon.ico` (Windows). The results
window uses it, and you can use it for a desktop launcher or shortcut.

## Quick start

```bash
mcmaille examples/example_of_input      # reads examples/example_of_input.dat
# or, without installing:
python -m mcmaille examples/example_of_input

# the two documented examples of the input section:
mcmaille examples/monoclinic_mc         # Monte Carlo search
mcmaille examples/monoclinic_grid       # grid search

# two-pass search with W, Nind and Rmax derived from the data:
mcmaille examples/monoclinic_mc --auto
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

The input is a plain text file `NAME.dat`, in the format of
[McMaille 4.00](https://www.cristal.org/McMaille/McMaille-v4.html): any `.dat` file written for McMaille
works unchanged. This section describes what the program actually does;
where the original manual and the McMaille 4.00 program disagree, it
follows the program and says so.

### General rules

- **Comments**: a line whose first non-blank character is `!` is ignored.
  Text after a `!` inside a line is ignored too (except in the title).
  Blank lines are skipped.
- **Title**: the first line that is not a comment is the title. It is
  copied into the report and is never interpreted.
- **Groups of numbers**: the following lines hold groups of numbers, in a
  fixed order (see the table below). The value of `Ngrid` decides which
  groups are present, and the sign of `Pmin` decides whether the limits
  line is present. Numbers are separated by spaces or commas. Exponents can
  be written `9e7` or `9D7`. A group may continue on the next line. Any
  text after the last number of a group is ignored, so a line such as
  `0.1  3   W, Nind` is valid.
- **Peaks**: after the last group, every line is one peak, until the end of
  the file.

| Ngrid | process | groups after the `Wavelength Zero Ngrid` line |
|---|---|---|
| `0` | Monte Carlo | symmetry codes · `W Nind` · `Pmin … Rmaxref` · [12 limits] · `Ntests Nruns` · peaks |
| `1` | grid search | symmetry codes · `W Nind` · `Pmin … Rmaxref` · [12 limits] · `Spar Sang` · peaks |
| `2` | Monte Carlo, then grid search | symmetry codes · `W Nind` · `Pmin … Rmaxref` · [12 limits] · `Spar Sang` · `Ntests Nruns` · peaks |
| `3` | black box, all seven crystal systems | peaks only |
| `-3` | black box, without triclinic | peaks only |
| `4` | black box + grid search | peaks only |

The 12 limits are present only when `Pmin` is negative.

### Two complete examples: Monte Carlo and grid search

The two examples index the same pattern (19 peaks measured at
λ = 0.49499 Å) in the same monoclinic search box, once with the **Monte
Carlo search** and once with the **grid search**. The files are in
[`examples/`](examples), commented line by line, and run as they are:

```bash
mcmaille examples/monoclinic_mc       # Example 1: Monte Carlo search
mcmaille examples/monoclinic_grid     # Example 2: grid search
```

The two files differ in **two lines only**:

| line | Example 1 – Monte Carlo | Example 2 – grid search |
|---|---|---|
| `Wavelength Zero Ngrid` | `0.49499  0.0000 0` → Ngrid = 0 | `0.49499  0.0000 1` → Ngrid = 1 |
| the line after the limits | `90000000 1` → **Ntests, Nruns** | `0.05 0.1` → **Spar, Sang** |

Changing `Ngrid` alone is not enough: the line after the limits must change
too (see the warning under Example 2).

#### Example 1: Monte Carlo search

[`examples/monoclinic_mc.dat`](examples/monoclinic_mc.dat):

```
1.85
! ============================================================================
! pyMcMaille - Example 1: MONTE CARLO search (Ngrid = 0), monoclinic only
! Lines starting with ! are comments.  The first other line (above) is the title.
! ============================================================================
! Wavelength (A)   zero point (deg, added to 2theta)   Ngrid (0 = Monte Carlo)
0.49499  0.0000 0
! Crystal systems: cubic  hex/rho  tetragonal  orthorhombic  monoclinic  triclinic
0 0 0 0 1 0
! W = column width (deg 2theta)   Nind = peaks allowed to stay unindexed
0.1  3
! Pmin  Pmax  Vmin  Vmax  Rmin  Rmax  Rmaxref   (Pmin < 0: 12 limits follow)
-2. 50. 600. 1010. 0.0075 0.2 0.35
! a_min a_max  b_min b_max  c_min c_max  alpha_min alpha_max  beta_min beta_max  gamma_min gamma_max
13.0 15.5 4.8 5.8 10.5 12.5 90. 90. 112.0 113.5 90. 90.
! MONTE CARLO:  Ntests (trials per run)   Nruns (number of runs)
90000000 1
! 2theta (deg)   intensity
2.12127 2.905429071804
4.24117 15.3215
4.46404 3.93522
5.22026 4.75359
5.2932  4.97372
5.3731  4.90784
5.58835 3.48865
5.81854 30.165
6.40555 5.32332
6.56062 43.9258
6.68768 27.8808
7.11295 11.0086
7.39154 6.66904
7.46437 10.6357
7.76617 11.782
7.83611 25.507
7.95126 22.7657
8.11536 26.2801
8.21946 10.0641
```

What each line means (line numbers count only the lines that are not
comments):

| line | values | meaning here |
|---|---|---|
| 1 | `1.85` | the title: here the pressure of the measurement, used as a label |
| 2 | `0.49499 0.0000 0` | λ = 0.49499 Å (synchrotron), no zero correction, **Ngrid = 0: Monte Carlo search** |
| 3 | `0 0 0 0 1 0` | search monoclinic cells only |
| 4 | `0.1 3` | during the search a calculated line within ±0.05° indexes a peak (±0.017° in the final hkl table); at most 3 of the 19 peaks may stay unindexed |
| 5 | `-2. 50. 600. 1010. 0.0075 0.2 0.35` | `Pmin` < 0, so the next line gives individual limits and `Pmax` = 50 is **ignored**; cell volume 600–1010 Å³; stop if Rp < 0.0075; keep refined cells with Rp < 0.2; `Rmaxref` = 0.35 (not used, see below) |
| 6 | `13.0 15.5 4.8 5.8 10.5 12.5 90. 90. 112.0 113.5 90. 90.` | a 13–15.5 Å, b 4.8–5.8 Å, c 10.5–12.5 Å, β 112–113.5°. The α and γ limits are ignored for a monoclinic search (both are 90°) |
| 7 | `90000000 1` | **Ntests = 9×10⁷** Monte Carlo trials at most, in **Nruns = 1** run |
| 8– | 19 lines | 2θ (deg) and intensity. The second value (4.24117) is larger than the first, so the positions are read as 2θ |

How the search runs: trial cells are drawn at random inside the box, and
every trial that indexes at least 19 − 3 = 16 peaks is refined. Ntests is
an upper limit. The run stops as soon as the same cell has been found more
than 5 times, here after 16 000 trials:

```
monoclinic MC -- 90.00M MC events x 1 run(s)
   box: a 13-15.5  b 4.8-5.8  c 10.5-12.5  beta 112-113.5   V 600.0-1010.0 A^3
   new best  Rp=0.0868  a=14.4588 b=5.4970 c=11.6054 beta=112.446  V=   852.52  P  unindexed=2
   done: 16.0k trials, 4414 refinements, 0.3 s (52.6k/s), 4 new cell(s); same cell found more than 5 times

 Best cells:
   #  system        L        a         b         c      alpha    beta   gamma        V     Rp    Ind    M(N)  Score
   1  monoclinic    P    14.4624    5.4955   11.6053  90.000 112.396  90.000    852.80  0.087 17/19    20.1   32.9
```

Result: monoclinic P, a = 14.462(16) Å, b = 5.4955(54) Å, c = 11.605(11) Å,
β = 112.396(41)°, **V = 852.8 ± 2.2 Å³**, 17 of 19 peaks indexed. The
trials are random: another seed (`--seed`) takes another path to the same
cell. Use `Nruns` > 1 to repeat the search in independent runs.

#### Example 2: grid search

[`examples/monoclinic_grid.dat`](examples/monoclinic_grid.dat):

```
1.85
! ============================================================================
! pyMcMaille - Example 2: GRID search (Ngrid = 1), monoclinic only
! Lines starting with ! are comments.  The first other line (above) is the title.
! ============================================================================
! Wavelength (A)   zero point (deg, added to 2theta)   Ngrid (1 = grid search)
0.49499  0.0000 1
! Crystal systems: cubic  hex/rho  tetragonal  orthorhombic  monoclinic  triclinic
0 0 0 0 1 0
! W = column width (deg 2theta)   Nind = peaks allowed to stay unindexed
0.1  3
! Pmin  Pmax  Vmin  Vmax  Rmin  Rmax  Rmaxref   (Pmin < 0: 12 limits follow)
-2. 50. 600. 1010. 0.0075 0.2 0.35
! a_min a_max  b_min b_max  c_min c_max  alpha_min alpha_max  beta_min beta_max  gamma_min gamma_max
13.0 15.5 4.8 5.8 10.5 12.5 90. 90. 112.0 113.5 90. 90.
! GRID:  Spar (step on a, b, c in A)   Sang (step on the angles in deg)
0.05 0.1
! 2theta (deg)   intensity
2.12127 2.905429071804
4.24117 15.3215
4.46404 3.93522
5.22026 4.75359
5.2932  4.97372
5.3731  4.90784
5.58835 3.48865
5.81854 30.165
6.40555 5.32332
6.56062 43.9258
6.68768 27.8808
7.11295 11.0086
7.39154 6.66904
7.46437 10.6357
7.76617 11.782
7.83611 25.507
7.95126 22.7657
8.11536 26.2801
8.21946 10.0641
```

Only two lines differ from Example 1:

| line | values | meaning here |
|---|---|---|
| 2 | `0.49499 0.0000 1` | **Ngrid = 1: grid search** |
| 7 | `0.05 0.1` | **Spar = 0.05 Å**, the step on a, b and c; **Sang = 0.1°**, the step on β |

How the search runs: every combination of the free parameters, from their
minimum to their maximum in steps of Spar or Sang, is tested:

| parameter | values tested | number |
|---|---|---|
| a | 13.00, 13.05, …, 15.50 Å | 51 |
| b | 4.80, 4.85, …, 5.80 Å | 21 |
| c | 10.50, 10.55, …, 12.50 Å | 41 |
| β | 112.0, 112.1, …, 113.5° | 16 |
| | **51 × 21 × 41 × 16** | **702 576 grid points** |

Grid points with a volume outside 600–1010 Å³ are skipped; α and γ stay at
90°. Every grid point that indexes at least 16 peaks is refined by least
squares, exactly as in the Monte Carlo search. The true cell therefore
need not lie on a grid node: some node only has to fall close enough to it
to index 16 peaks.

```
monoclinic GRID -- grid steps 0.05, 0.05, 0.05, 0.1
   box: a 13-15.5  b 4.8-5.8  c 10.5-12.5  beta 112-113.5   V 600.0-1010.0 A^3
   702.6k grid points
   new best  Rp=0.0872  a=14.4563 b=5.4968 c=11.6113 beta=112.462  V=   852.66  P  unindexed=2
   new best  Rp=0.0869  a=14.4563 b=5.4968 c=11.6113 beta=112.462  V=   852.66  P  unindexed=2
   done: 701.7k trials, 49480 refinements, 0.8 s (848.3k/s), 8 new cell(s)

 Best cells:
   #  system        L        a         b         c      alpha    beta   gamma        V     Rp    Ind    M(N)  Score
   1  monoclinic    P    14.4624    5.4955   11.6053  90.000 112.396  90.000    852.80  0.087 17/19    20.1   32.9
```

Result: the same cell, with the same uncertainties, as Example 1. The grid
is deterministic: every run gives exactly the same result. Its cost is the
number of grid points, the product of (range/step + 1) over the free
parameters. Halving both steps (`0.025 0.05`) multiplies it by about 15;
with `0.02 0.05` there are 126 × 51 × 101 × 31 = 20.1 million points
(19 s), again with the same result. The first grid search after
installing also takes some extra seconds to compile the grid code, once.

> ⚠️ **Turning a Monte Carlo input into a grid input.** Change `Ngrid` to
> 1 **and** replace the `Ntests Nruns` line by a `Spar Sang` line. If you
> change only `Ngrid`, `90000000 1` is read as Spar = 9×10⁷ Å and
> Sang = 1°: the grid has a single point per cell edge, and nothing is
> found. pyMcMaille stops with a message when Spar or Sang cannot be grid
> steps (allowed: 0 < Spar ≤ 2 Å, 0 < Sang ≤ 10°). It also stops when Ntests
> or Nruns cannot be trial counts (whole numbers ≥ 1), which reveals a
> missing or misplaced line.

#### Both searches in one run

With `Ngrid = 2` the Monte Carlo search runs first and the grid search
second. The file needs **both** lines after the limits, grid steps first:

```
1.85
0.49499  0.0000 2
0 0 0 0 1 0
0.1  3
-2. 50. 600. 1010. 0.0075 0.2 0.35
13.0 15.5 4.8 5.8 10.5 12.5 90. 90. 112.0 113.5 90. 90.
! Spar Sang (grid steps) first
0.05 0.1
! then Ntests Nruns (Monte Carlo)
90000000 1
2.12127 2.905429071804
…
```

#### Which search to choose

| | Monte Carlo (`Ngrid = 0`) | grid search (`Ngrid = 1`) |
|---|---|---|
| explores | random trial cells in the box | every node of a regular grid in the box |
| suited to | wide boxes and unknown cells, all systems | narrow boxes around an expected cell; cubic to orthorhombic, and monoclinic with small boxes |
| cost | stops by itself when the same cell keeps coming back | fixed by the number of grid points, which grows fast with the box size and the number of free parameters |
| repeated runs | random (`--seed` makes a run repeatable) | always the same result |
| triclinic | yes | no |

For a pressure series in the diamond anvil cell, once the cell is known at
one pressure, a grid search in a narrow box around it is fast and
exhaustive at the next pressures. In the results window, *Use as search
limits* sets such a box around the selected cell (a margin in % on the
lengths and in degrees on β). Then choose *Grid search (Ngrid 1)* in the
*Mode* menu of the *Search setup* tab and press *Run*.

### Line by line reference

#### Title

Any text, or an empty line. The line itself is required: the first line
that is not a comment is always taken as the title.

#### `Wavelength  Zero  Ngrid`

- **Wavelength** (Å). Give a **negative** value for a verbose run: the sign
  is removed, and the report also lists every cell proposal that was stored.
  For Cu Kα data, strip Kα2 before peak hunting. If the first peak has
  d > 30 Å (proteins, large cells), divide the wavelength by 10 and multiply
  the cell parameters found by 10.
- **Zero** (degrees 2θ). Added to every peak position before the search
  (after the conversion of d spacings to 2θ). If your measured positions are
  too high by 0.01°, enter `-0.01`. Independently of this value, pyMcMaille
  refines a residual zero shift for each final cell (disable with
  `--no-zero`).
- **Ngrid**: the process, see the table above.

#### Symmetry codes (manual modes)

Six integers, in this order: cubic, hexagonal/rhombohedral, tetragonal,
orthorhombic, monoclinic, triclinic. `0` = do not search, `1` = search.
The second code selects the trigonal family:

| 2nd code | searched |
|---|---|
| `0` | none |
| `1` | hexagonal / trigonal (P lattice, hexagonal axes) |
| `2` | rhombohedral (R lattice, in hexagonal axes) |
| `3` | both (pyMcMaille extension; McMaille 4.00 does not accept it) |

The selected systems are searched in the order cubic, hexagonal,
rhombohedral, tetragonal, orthorhombic, monoclinic, triclinic.

#### `W  Nind` (manual modes)

- **W** (degrees 2θ): full width of the columnar peak, the same at all
  angles; it is the tolerated error on the peak positions. During the
  search, a peak is indexed when a calculated line falls within ±W/2 of it,
  and it contributes to Rp with the weight 1 − |Δ2θ|/(W/2). In the final
  hkl table of the report, a peak counts as indexed only within the
  stricter ±W/6. **Choose W from the precision σ of your peak positions:
  W ≈ 16–20 σ** (see
  [Choosing W, Nind, Rmin, Rmax and Rmaxref](#choosing-w-nind-rmin-rmax-and-rmaxref)).
  As a rough guide, this is typically 0.2–0.3° for laboratory Cu Kα data
  and 0.05–0.15° for synchrotron data. Too small a W misses the true cell;
  a much larger W produces many false proposals. `--auto` measures σ and
  sets W for you (see [Automatic choice](#automatic-choice---auto)).
  **Negative W**: each peak line then has a third number, the width of that
  peak, and all widths are multiplied by −W (`-1` keeps them as given,
  `-2` doubles them).
- **Nind**: the largest number of peaks allowed to stay unindexed. A trial
  cell is refined when it indexes at least N − Nind of the N peaks
  (pyMcMaille also refines proposals that index a few peaks fewer, see
  `--refine-margin`). A refined cell is kept only if at most Nind peaks
  remain unindexed. A larger Nind tolerates impurity peaks, but the search
  is slower and returns more false cells. 2–6 is usual for 20 peaks.

#### `Pmin  Pmax  Vmin  Vmax  Rmin  Rmax  Rmaxref` (manual modes)

- **Pmin, Pmax** (Å): range of all cell edges a, b, c. In this form the
  angles range over 90–120° for the monoclinic β and 60–120° for the
  triclinic α, β, γ. `Pmin` must be positive.
- **Negative Pmin**: `Pmax` is ignored, and the next line gives the 12
  individual limits (only the sign of `Pmin` matters).
- **Vmin, Vmax** (Å³): range of the cell volume of the trial cells, for all
  systems.
- **Rmin**: the search stops as soon as a refined cell has Rp < Rmin. In the
  manual modes this ends all searches. A **negative** Rmin never stops the
  search early, and is the safest choice when correctness comes first (see
  [Choosing W, Nind, Rmin, Rmax and Rmaxref](#choosing-w-nind-rmin-rmax-and-rmaxref)).
- **Rmax**: a refined cell is kept when Rp < Rmax, Rp computed on the
  indexed peaks only is below 0.15 (fixed), and at most Nind peaks are
  unindexed. Choose it from the Rp expected for the correct cell,
  Rp_true ≈ f_u + 1.6 σ/W: Rmax = Rp_true + 0.10 to 0.15, and at least 0.20
  (see [Choosing W, Nind, Rmin, Rmax and Rmaxref](#choosing-w-nind-rmin-rmax-and-rmaxref)).
  **Negative Rmax**: |Rmax| is used, and it is lowered by 5% at a time,
  down to about 0.20, when a system produces too many cells. Once more than
  50 cells of a system have been kept (repeats included), each further
  kept cell lowers Rmax while the ratio of trials to kept cells is below
  100 (cubic), 1000 (hexagonal, rhombohedral, tetragonal), 10⁴
  (orthorhombic) or 10⁵ (monoclinic, triclinic).
  **Rmax > 0.5** enables the **two-phase mode**: the report then also lists
  pairs of cells that together index all but at most 10 peaks. Use at least
  30 peaks, a large Nind (about 18 for 30 peaks), Rmax ≈ 0.6 and limit the
  search to the higher-symmetry systems.
- **Rmaxref**: must be present, but it does not change the search. The
  McMaille manual describes Rp < Rmaxref as a criterion for refining a trial
  cell. In the McMaille 4.00 program, however, a trial cell is refined
  whenever it indexes at least N − Nind peaks, and Rmaxref only sets the
  "icode" label of the `.imp` file. pyMcMaille does the same: it reads the
  value, prints it in the report and writes it back when it saves a `.dat`
  file. Any value works; 0.40 is a good default.

#### 12 limits (only when `Pmin` < 0)

```
a_min a_max  b_min b_max  c_min c_max  alpha_min alpha_max  beta_min beta_max  gamma_min gamma_max
```

Lengths in Å, angles in degrees. Each crystal system uses only its free
parameters; the other values must be present but are ignored:

| system | limits used |
|---|---|
| cubic | a |
| hexagonal, rhombohedral (hexagonal axes) | a, c |
| tetragonal | a, c |
| orthorhombic | a, b, c |
| monoclinic (unique axis b) | a, b, c, β |
| triclinic | a, b, c, α, β, γ |

The limits bound the trial cells. The refinement of a promising cell is not
bound by them, so a final cell can lie slightly outside.

#### `Spar  Sang` (only when Ngrid = 1 or 2)

Grid steps: `Spar` in Å for the cell edges, `Sang` in degrees for the
angles. Smaller steps are safer but slower. Suggested values: cubic
0.005–0.01; hexagonal, rhombohedral, tetragonal 0.01–0.05; orthorhombic
0.03–0.20; monoclinic 0.05–0.30 with `Sang` 0.05–0.20. There is no grid
search in triclinic: with Ngrid = 1 triclinic is skipped, with Ngrid = 2 it
is searched by Monte Carlo only.

Every grid point that indexes enough peaks is refined, so the grid does not
have to hit the cell exactly. A step well below the size of the search box
is enough. The number of grid points is printed when the grid search starts.

A complete grid input is [Example 2](#example-2-grid-search); the warning
under it describes the most common mistake.

#### `Ntests  Nruns` (only when Ngrid = 0 or 2)

- **Ntests**: the number of Monte Carlo trials in each run, for each
  selected system. Orders of magnitude: cubic 500–1000, hexagonal and
  tetragonal 10⁴–10⁵, orthorhombic 10⁶–10⁷, monoclinic 10⁷–10⁸, triclinic
  10⁹ or more.
  **Negative Ntests**: one value for all systems, scaled by symmetry:
  |Ntests| in cubic, ×20 in hexagonal, rhombohedral and tetragonal, ×400 in
  orthorhombic, ×8000 in monoclinic and ×160 000 in triclinic. The McMaille
  manual gives ×50 per step, but the McMaille 4.00 program multiplies by 20,
  and pyMcMaille follows the program.
- **Nruns**: the number of independent runs (at least 1).
- Both must be whole numbers (`90000000`, `9e7` and `-1000` are fine).

A run ends before Ntests trials when a refined cell has Rp < Rmin, when the
same cell has been found more than 5 times (as in McMaille; change it with
`--nsol-stop`), at the `--time-limit`, with Ctrl-C, or with the **Stop**
button of the results window. So Ntests is an upper limit.

#### Peak lines

One peak per line, until the end of the file:

```
position  intensity            (W > 0)
position  intensity  width     (W < 0)
```

- **Position**: 2θ in degrees, in increasing order, or d in Å, in decreasing
  order. The program decides from the first two peaks: if the second value
  is smaller than the first, all values are d spacings. They are converted
  to 2θ with the wavelength, so the wavelength is needed even for d input.
  The zero point is then added. Positions must lie between 0 and 180°.
- **Intensity**: any scale. The intensities only weight the profile factor
  Rp, so strong peaks count more; see
  [What the intensities are used for](#what-the-intensities-are-used-for).
- **Width** (only when W < 0): the width of the peak in degrees 2θ,
  multiplied by −W.
- **How many**: at least 3 (pyMcMaille), 12–20 recommended, at most 100. The
  black box mode uses the first 20.
- Positions must be **accurate** and, as far as possible, from a single
  phase: remove the peaks of known impurities (Nind tolerates a few
  unknown ones). In the results window you can exclude peaks and save the
  file again: excluded peaks are written as `!` comment lines.

#### What the intensities are used for

> The intensities are **only weights in one quantity, the profile factor
> Rp**. They are never compared with calculated intensities: the program
> has no atomic model and computes reflection positions only.

**Where they enter: Rp.** Every observed peak is matched to the nearest
calculated reflection within ±W/2, and

**Rp = [ Σ I(unindexed peaks) + Σ I · |Δ2θ| / (W/2) over the indexed peaks ] / Σ I(all peaks)**

A strong peak left unindexed costs a lot and a weak one costs little; a
misplaced strong peak weighs more than a misplaced weak one. Rp2, the
misfit of the indexed peaks alone (fixed limit 0.15), is weighted the same
way. Through Rp, the intensities influence:

- the Monte Carlo search, which accepts moves that lower Rp;
- which refined cells are kept (Rp < Rmax and Rp2 < 0.15), and when the
  search stops (Rp < Rmin);
- which copy of a lattice is kept when the search finds the same lattice
  several times;
- the final ranking, Score = 100 / (Rp · N₂₀) × symmetry factor;
- the choice between the two final refinements (wide-first and
  narrow-first window);
- `--auto`, where Rmax comes from f_u, the intensity fraction of the peaks
  the cell leaves unindexed;
- the two-phase mode, through Rp2.

**Where they play no role:**

- **Assigning peaks to reflections** is purely by position: peaks are taken
  in increasing 2θ, each to the closest free reflection.
- **The least-squares refinements.** During the search the weights depend
  only on d2θ/dQ. In the final refinement they are equal, or come from the
  individual widths (W < 0). The cell parameters and their esd's therefore
  do not depend on the intensities.
- **Nind** counts peaks: a weak stray peak uses up one unindexed slot just
  like a strong one.
- **M(N) and F(N)** depend only on the positions and on the number of
  calculated reflections.
- **Lattice centring and supercell detection** use which reflections are
  needed, not how strong they are. There is no check of absences beyond the
  lattice centring, which is why the reported space group is the
  holohedral one.
- **The black box mode** keeps the first 20 peaks by angle, not the 20
  strongest.

They are also shown: as relative intensity in the peak tables of the
report, and as the heights of the Lorentzians in the results window.

**In practice:**

- **The scale is arbitrary.** Only ratios matter, so peak heights or
  integrated areas both work, as long as they are consistent.
- **A strong peak the cell cannot explain dominates Rp.** In the diamond
  anvil cell this is typically a gasket or pressure-medium line. It can
  push the Rp of the correct cell above Rmax: remove known impurity peaks,
  or lower their intensity, or raise Rmax. The original McMaille manual
  gives the same advice for dominant peaks.
- **A weak spurious peak barely changes Rp,** but it still takes one of the
  Nind unindexed slots and can pull the refinement if it gets assigned.
  Weak and doubtful peaks are better left out.
- **If your intensities are unreliable** (spotty rings, strong preferred
  orientation), you can give every peak the same intensity, for example 1.
  Rp then counts peaks equally. The trade-off is that a strong, certain
  peak no longer counts more than a weak, doubtful one.
- **A peak with intensity 0** is ignored by Rp but still counts toward Nind
  and in the refinements. The program warns about intensities ≤ 0.

### Black box mode

A black box file has only the title, the `Wavelength Zero Ngrid` line with
`Ngrid` = 3, -3 or 4, and the peaks (position, intensity):

```
1.85
0.49499  0.0000 -3
2.12127 2.905429071804
4.24117 15.3215
…
```

Do not leave the manual-mode lines in it: McMaille 4.00 would read them as
peaks. pyMcMaille recognises them (the line of six symmetry codes gives
them away) and stops with an error message. All the other parameters are
fixed, as in McMaille 4.00:

| parameter | value |
|---|---|
| W | 0.30 × λ / 1.54056 (0.096° for λ = 0.49499 Å) |
| Nind | 3 |
| Rmin, Rmax | 0.02, 0.15 |
| Spar, Sang (Ngrid 4) | 0.02 Å, 0.05° |
| peaks | the first 20 |

The search limits and the number of trials come from d1, d2 and d3, the d
spacings of the first three peaks plus 0.04 Å:

| system | cell limits | volume (Å³) | trials |
|---|---|---|---|
| cubic | a from 0.9·d1 to 3.1·d1 | a range cubed | 0.5 per Å³ of that range (at most 10 000), 1 run |
| hexagonal | a 2 to 2.1·d1, c 2 to 3.1·d1 (at most 30) | 8 to a²c (at most 4000) | 5 × Vmax, 10 runs |
| rhombohedral | a 2 to 2.1·d1, c 2 to 6.1·d1 (at most 60) | 8 to a²c (at most 4000) | 5 × Vmax, 10 runs |
| tetragonal | a 2 to 2.1·d1, c 2 to 4.1·d1 (at most 30) | 8 to a²c (at most 4000) | 5 × Vmax, 10 runs |
| orthorhombic | a, b, c 2 to 2.1·d1, 2.1·d2, 2.1·d3 (at most 20) | shells of 500 up to abc (at most 3000) | 20 per Å³ of each shell, 10 runs |
| monoclinic | a, b 2 to 2.1·d1, c 2 to 2.1·d2 (at most 20), β 90–120° | shells of 500 up to abc (at most 3000) | 200 per Å³ of each shell, 20 runs |
| triclinic | a, b, c 2 to 1.5·d1, 1.5·d2, 1.5·d3 (at most 20), angles 60–120° | shells of 250 up to abc (at most 2000) | 4000 per Å³ of each shell, 20 runs |

A cell with Rp < 0.02 ends the searches of its own system and of the
systems of lower symmetry rank (cubic and rhombohedral 6, hexagonal and
tetragonal 4, orthorhombic 2, monoclinic and triclinic 1). Systems of equal
or higher rank are still searched: a hexagonal hit does not prevent the
rhombohedral and tetragonal searches. The run also
writes `NAME-new.dat`, a manual-mode file for a follow-up cubic search with
wider limits, which you can edit for other systems.

### Differences from McMaille 4.00 when reading

- Comment lines may be indented (McMaille 4.00 recognises `!` only in the
  first column).
- The second symmetry code accepts `3` (hexagonal + rhombohedral).
- Peaks given out of order are sorted, with a warning.
- Positions outside 0–180°, fewer than 3 peaks, missing values and
  manual-mode lines left in a black box file stop the program with a
  message that names the problem.

## Choosing W, Nind, Rmin, Rmax and Rmaxref

> **This is the most important choice in an indexing run.** Rmin and Rmax
> are values of the profile factor Rp, and Rp depends on the column width W
> and on how precise your peak positions are. So do not copy "typical"
> values: derive W, Rmax and Rmin from two numbers you can estimate, the
> precision σ of your peak positions and the intensity fraction of the
> peaks you cannot vouch for. That avoids the two ways a run can go wrong:
> the correct cell is **rejected** (W or Rmax too small), or the search
> **stops early on a wrong cell** (Rmin too large). The recipe below puts
> correctness before speed.

### What Rp measures

For a trial cell, every observed peak is matched to the closest calculated
reflection not already taken by another peak, within ±W/2:

**Rp = [ Σ I(unindexed peaks) + Σ I · |Δ2θ| / (W/2) over the indexed peaks ] / Σ I(all peaks)**

Rp therefore has two parts:

- **f_u**: the fraction of the total intensity in peaks the cell cannot
  index (impurities, gasket or pressure-medium lines, or a wrong cell).
- **m**: the mean misfit of the indexed peaks in units of W/2, weighted by
  intensity.

**Rp = f_u + (1 − f_u) · m.** The program also uses **Rp2 = m**, the Rp of
the indexed peaks alone, with a **fixed limit of 0.15** that cannot be
changed. A cell whose indexed peaks are, on average, too far from the
calculated lines is rejected whatever Rmax is.

### What each parameter does

| parameter | role | too small | too large | negative value |
|---|---|---|---|---|
| **W** | tolerance on peak positions (deg 2θ) | the correct cell has m > 0.15 and is rejected | many wrong cells index the peaks by chance: slower, more candidates to sort | the third column of the peak lines (individual widths) is used, multiplied by −W |
| **Nind** | peaks allowed to stay unindexed | the correct cell is rejected if the pattern has more extra peaks than Nind | more wrong cells pass, slower | – |
| **Rmax** | a refined cell is kept if Rp < Rmax (and m < 0.15, and ≤ Nind unindexed) | the correct cell is rejected: "No cell found" | more wrong cells stored: slower, **not less correct**, because the final ranking (Score, M(N)) sorts them | Rmax is lowered automatically during the run, to save time |
| **Rmin** | the search **stops** when a refined cell has Rp < Rmin; in the manual modes this ends **all** remaining searches | never reached: the search runs to the end | a wrong cell with a low Rp can end the search early | never stop |
| **Rmaxref** | none: it must be present, but McMaille 4.00 and pyMcMaille do not use it (see the [reference](#pmin--pmax--vmin--vmax--rmin--rmax--rmaxref-manual-modes)) | – | – | – |

### The Rp of the correct cell

For the correct cell, the misfits are just the random errors of the peak
positions. If σ is their rms value (deg 2θ), the mean |Δ2θ| is about 0.8σ,
so

**m ≈ 1.6 σ / W**  and  **Rp_true ≈ f_u + 1.6 σ / W**.

- A **zero-point error** z adds to every misfit, because the search does not
  refine the zero point (only the final refinement does): use
  σ_eff = √(σ² + (1.25 z)²) in place of σ. This gives σ when z is small and
  1.25|z| (a mean misfit of |z|) when the zero error dominates.
- During the search each promising cell is refined inside the window, so
  the Rp the search reports is somewhat lower than this estimate. The
  formula is a cautious upper estimate, which is the right side to err on
  when choosing Rmax.

The relation was checked on a 26-peak triclinic experimental pattern
(λ = 0.409447 Å, σ = 0.005° from the residuals of the correct cell). The
same pattern was searched with four widths, with Rmin = −1 and Rmax = 0.40
(Rp and m are given for the correct cell; times on 2 cores):

| W | W/σ | m predicted | m of the correct cell | its Rp | Rp reported by the search | cells stored | search time |
|---|---|---|---|---|---|---|---|
| 0.04° | 8 | 0.20 | 0.207 | 0.219 | 0.114 | 1 | 137 s |
| 0.06° | 12 | 0.13 | 0.143 | 0.149 | 0.079 | 13 | 44 s |
| 0.09° | 18 | 0.089 | 0.095 | 0.102 | 0.057 | 341 | 52 s |
| 0.12° | 24 | 0.067 | 0.072 | 0.078 | 0.047 | 3430 | 114 s |

"m of the correct cell" and "its Rp" are computed for the final cell as it
is, without the refinement inside the window that the search applies to
every promising cell. That refinement explains the lower Rp the search
reports.

The correct cell ranked first in all four runs, and the measured m follows
1.6 σ/W closely. At W = 0.06° the correct cell's m (0.143) is already close
to the 0.15 limit before refinement. At W = 0.04° (8σ) it is above the
limit: the search found the cell only once, after refining it inside the
window. It also took three times longer, because a run ends early only when
the same cell keeps coming back. The narrower W is relative to σ, the more
the success depends on that refinement. At W = 0.12° (24σ) the correct cell
is safe, but ten times more wrong cells have to be stored and sorted.

The monoclinic [Example 1](#example-1-monte-carlo-search) follows the
recipe: σ = 0.0048°, W = 0.1° = 21σ, two unindexed peaks with 3.2 % of the
intensity. It predicts Rp_true = 0.032 + 1.6 × 0.0048 / 0.1 = 0.109; the
correct cell has 0.099, and the search reports 0.087.

### Recipe (correctness first)

1. **Estimate σ**, the precision of your peak positions in degrees 2θ.
   Take it from your peak fitting, or from a first run: the report gives
   `sigma(2theta)` for every refined cell. If the zero shift z is clearly
   larger than its esd, use σ_eff = √(σ² + (1.25 z)²).
2. **Set W ≈ 16–20 σ.** The correct cell then has m ≈ 0.10–0.08 even
   before any refinement, below the 0.15 limit also when a few peaks are
   worse than average (`--auto` uses 16σ). Much larger widths (above about
   25σ) multiply the wrong candidates and the time, and make the outcome
   depend more on luck (see [`--auto`](#automatic-choice---auto)). With
   individual widths (W < 0), apply the same rule to each peak:
   Wᵢ ≈ 16–20 σᵢ.
3. **Set Nind** to the number of peaks you cannot vouch for (gasket,
   pressure medium, diamond, other phases), plus 1. Estimate their
   intensity fraction f_u.
4. **Predict Rp_true = f_u + 1.6 σ / W** and set
   **Rmax = Rp_true + 0.10 to 0.15, and at least 0.20.** Use a positive
   value: a negative Rmax lowers itself during the run to save time.
5. **Set Rmin = −1** (never stop early). A wrong cell, especially a
   low-symmetry cell or a supercell with many reflections, can reach a low
   Rp by chance, and stopping on it would also cancel the remaining
   searches. If you prefer speed, use Rmin ≈ Rp_true / 2.
6. **Set Rmaxref = 0.40.** It has no effect.
7. **Repeat the search** with `Nruns` ≥ 3: the correct cell should come
   back in every run.
8. **Check the result** (see below), and if σ from the report differs much
   from your estimate, adjust W and Rmax and run again.

### Checking the result

The correct cell usually shows all of these:

- its Rp is close to or below the predicted Rp_true, and its m is close to
  1.6 σ/W;
- the unindexed peaks are ones you can explain (impurities, gasket, medium);
- its Score is clearly ahead of the second cell, with M(20) above about
  10–20 (on the triclinic pattern above: Score 26.8 against 11.7 for the
  next cell);
- it comes back in every run.

A best Rp much **higher** than predicted means extra peaks or a wrong cell.
A best Rp much **lower** than predicted means σ was overestimated: W can
then be reduced.

### Worked example

For the triclinic pattern above (σ = 0.005°, zero point calibrated, two weak
extra peaks with about 1 % of the intensity, triclinic search):

- W = 16–20 σ = 0.08–0.10° → **W = 0.09**;
- **Nind = 3**;
- Rp_true ≈ 0.01 + 1.6 × 0.005 / 0.09 ≈ 0.10 → **Rmax = 0.25**;
- **Rmin = −1**, **Rmaxref = 0.40**, **Nruns = 3**.

```
0.09  3
 -2. 50. 100. 250. -1 0.25 0.40
 6. 8. 3. 5. 6. 8. 70. 100. 90. 115. 80. 100.
100000000 3
```

### Automatic choice: `--auto`

```bash
mcmaille NAME --auto
```

`--auto` applies the recipe above by itself, in **two passes**:

1. **Pass 1** runs with the parameters of your input file, made permissive
   so that the correct cell is neither cut short nor discarded: Rmin = −1
   and Rmax = 0.35 (or your Rmax, if larger).
2. **Calibration.** On the best cell of pass 1 the program measures:
   - **σ**, the precision of the peak positions. It takes the residuals
     2θ_obs + zero − 2θ_calc of the peaks within ±W/2, rejects those beyond
     3σ (extra peaks that fall near a calculated line by chance), and takes
     the rms of the others with the degrees of freedom of the fit (n − p);
   - the **zero shift** z ± σ_z, from the final refinement.

   From these it sets:

   | parameter | value used in pass 2 |
   |---|---|
   | effective σ | σ_eff = √(σ² + 1.25² · max(0, z² − σ_z²)): a zero shift within its own uncertainty adds nothing |
   | **W** | **16 σ_eff**, so that the correct cell has m ≈ 0.10, a margin of 0.05 below the fixed 0.15 limit. It is kept between ¼ and 4 times the W of pass 1. Individual widths (W < 0) keep their ratios, with their median set to 16 σ_eff |
   | **Nind** | the number of peaks the pass-1 cell leaves unindexed at the new W, plus 1, and never less than the Nind of your file |
   | **Rmax** | the expected Rp of the correct cell, f_u + (1 − f_u) · 1.6 σ_eff / W, plus 0.15, kept between 0.20 and 0.45 |
   | **Rmin** | −1 |
   | **Nruns** | at least 3 |

   The mode, the crystal systems, the search limits, Ntests, Spar and Sang
   stay as in your file. Pass 2 uses a different random seed (seed + 1
   with `--seed`).
3. **Pass 2** searches again with these values.
4. **Check.** The best cells of the two passes are compared. If they are
   not the same lattice, the screen and the report give a warning, and you
   should compare the two reports before trusting either.

**Why 16σ and not more?** A wider window does not lose the correct cell,
but it lets wrong cells index more peaks by chance. It also makes the
search produce many slightly wrong copies of the correct cell, so finding
a good copy becomes a matter of luck. On the triclinic pattern above, a
first version of `--auto` using about 25σ once ranked a wrong cell first.
With 16σ, three runs with different seeds all gave the correct cell first,
with W ≈ 0.10°, the value of the worked example.

**Output files:**

| file | contents |
|---|---|
| `NAME_report.txt` | the report of **pass 2**. At the top, an *AUTOMATIC PARAMETERS* section gives pass 1, the measured σ and zero shift, the derived parameters, pass 2 and the result of the check |
| `NAME_cells.csv`, `NAME.ckm` | the cells of pass 2 |
| `NAME_pass1_report.txt`, `NAME_pass1_cells.csv`, `NAME_pass1.ckm` | the same for pass 1 |
| `NAME-auto.dat` | the input of pass 2, ready to use again (not written in the black box mode, whose files cannot hold W) |

The results window shows pass 2, with the derived parameters in the
*Search setup* tab; its *Run* button runs a single search with them.

On the triclinic pattern above (W = 0.06 in the file):

```
 AUTO MODE - calibration on the best cell of pass 1:
   Pass 1 : parameters of the input file, with Rmin = -1 and Rmax = 0.35
            W = 0.0600 deg, Nind = 3 -> best cell:
            triclinic P  a=4.3171 b=7.0360 c=7.4193  al=77.09 be=87.26 ga=87.58  V=219.30  Rp=0.080  21/26  Score=25.1
   Measured on that cell (24 peaks within +-W/2, 1 rejected as outliers):
            sigma(2theta) = 0.0060 deg, zero shift = +0.0049 +- 0.0047 deg
            effective sigma for the search = 0.0063 deg (zero shift included)
   Pass 2 parameters (README: "Choosing W, Nind, Rmin, Rmax and Rmaxref"):
            W    = 16 x effective sigma = 0.1006 deg   (pass 1: 0.0600 deg = 9.5 sigma)
            Nind = 3   (2 peak(s) unindexed at this W, 0.7 % of the intensity: #3 #10)
            expected Rp of the correct cell = 0.106  ->  Rmax = 0.256, Rmin = -1, Nruns = 3

 AUTO MODE - pass 2 of 2
 Best cells:
   #  system        L        a         b         c      alpha    beta   gamma        V     Rp    Ind    M(N)  Score
   1  triclinic     P     4.3198    7.0364    7.4215  77.106  87.225  87.560    219.52  0.050 23/26    22.7   48.6
   2  triclinic     P     4.9489    6.9478    7.5059 101.811  96.118  96.545    248.72  0.076 20/26    15.9   21.2
   3  triclinic     P     4.4537    7.6078    7.6432  72.604  87.409  75.951    239.63  0.094 21/26    12.3   19.7
 AUTO MODE: both passes give the same lattice (pass 1 27.2 s, pass 2 26.6 s).
```

Compared with pass 1, the correct cell now indexes more peaks (23/26
instead of 21/26 within ±W/6) and stands out more clearly from the next
cell (Score 48.6 against 21.2). On Example 1, whose W = 0.1° was already
about 18σ, `--auto` sets W = 0.090° and gives the same cell in both passes.

**Limits.**
- `--auto` costs two searches, the second with at least 3 runs: typically
  two to four times a single run.
- It needs pass 1 to find the correct cell. If pass 1 finds no cell, the
  program reports pass 1 and says that it could not calibrate. Then widen
  the search limits, or raise W or Nind, by hand.
- If pass 1 finds a wrong cell, the calibration is wrong too. The usual
  signs are a large σ, many unindexed peaks, and two passes that disagree;
  the warnings point to them.
- It cannot be combined with the two-phase mode (Rmax > 0.5).

## Output files

For an input `NAME.dat`:

| file | content |
|---|---|
| `NAME_report.txt` | The readable report: result at a glance, input summary, search summary, detailed best solutions (refined cell with esd's, uncertainty table with σ, 95 % intervals and correlations, zero shift, M(N), F(N), Rp, full hkl table with unindexed peaks), ranked list of all cells, best cell of each crystal system |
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
  the last run. *About* shows the credits, the link to the original
  McMaille and the reference to cite.

The window needs **tkinter** and **matplotlib**. matplotlib is installed with
pyMcMaille. tkinter ships with most Python builds; on Debian/Ubuntu install it
with `sudo apt install python3-tk`.

## Uncertainties of the refined cells

Every cell detailed in the report (and every cell in the CSV table and in the
results window) comes with a standard uncertainty, σ, for each free cell
parameter, for the volume and for the zero shift. This section explains how
they are obtained, what they include and what they do not.

### The final refinement

After the search, each reported cell is refined by least squares on the
observed peak positions:

- **Data**: the indexed peaks only, i.e. those with a calculated line within
  ±W/6. Each peak keeps a single reflection: the closest one not already
  taken by another peak.
- **Parameters** (p in total): the independent terms of the reciprocal
  metric, on which Q = 1/d² depends linearly (cubic 1, hexagonal,
  rhombohedral and tetragonal 2, orthorhombic 3, monoclinic 4, triclinic 6),
  plus the zero shift z. z is not refined with `--no-zero`, or when there
  are too few peaks.
- **Function minimised**: S = Σᵢ wᵢ [2θ_obs,i + z − 2θ_calc,i]², summed over
  the n peaks used, by Gauss–Newton iterations.
- **Weights**: wᵢ = 1 when W > 0. When individual widths are given (W < 0),
  wᵢ = (W̄/Wᵢ)², W̄ being the mean width of the peaks used, so a peak
  twice as broad counts four times less.

### From the fit to the σ's

1. **Error scale from the data.** The error of one peak position is not
   assumed: it is estimated from the residuals,
   s² = S_min / (n − p),
   where n − p is the number of degrees of freedom. The report prints s as
   `sigma(2theta)`. A fit that leaves larger residuals therefore gives
   larger σ's.
2. **Covariance of the fitted parameters**:
   C_p = s² (JᵀWJ)⁻¹, with Jᵢₖ = ∂rᵢ/∂pₖ = −(d2θ/dQ)ᵢ · ∂Qᵢ/∂pₖ evaluated
   analytically at the solution.
3. **Propagation to the reported quantities** (a, b, c, α, β, γ, V, z):
   C = G C_p Gᵀ, where G = ∂(a, …, V, z)/∂p is computed by central
   differences. The σ of each quantity is the square root of the
   corresponding diagonal element of C. This first-order propagation is
   accurate because the relative errors are small (typically 0.01–0.3 %).
4. **95 % confidence interval**: value ± t·σ. t is the two-sided 95 %
   quantile of Student's t distribution with n − p degrees of freedom. It
   accounts for s itself being estimated from few residuals: t = 12.7 for 1
   degree of freedom, 4.30 for 2, 2.57 for 5, 2.23 for 10, 2.09 for 20 and
   1.96 for many. With few peaks, use the interval rather than ±2σ.

In the report, the cell line `a = 14.462(16)` gives σ in units of the last
digits. The UNCERTAINTIES table gives σ, σ relative to the value, the 95 %
interval and a jackknife σ (see below) for each free parameter, V and z.

### The volume

V is calculated from the refined cell, and σ(V) is propagated from the
**full covariance matrix**:

σ²(V) = Σⱼ Σₖ (∂V/∂pⱼ)(∂V/∂pₖ) cov(pⱼ, pₖ).

Correlations between the parameters change σ(V) considerably, so use the
reported σ(V). Do not recompute it from σ(a), σ(b), σ(c) and σ(β) with the
independent-error formula (for monoclinic,
(σV/V)² = (σa/a)² + (σb/b)² + (σc/c)² + (cot β · σβ)²). The report prints
both numbers. For the examples of the input section (Monte Carlo and grid
search give the same cell), with the zero refined:

```
     parameter            value       sigma   rel.sigma     95% interval (t = 2.18)      jackknife
     a (A)              14.462       0.016    0.108 %         14.429 .. 14.496         0.011
     b (A)              5.4955      0.0054    0.099 %         5.4837 .. 5.5074         0.0054
     c (A)              11.605       0.011    0.097 %         11.581 .. 11.630         0.0097
     beta (deg)        112.396       0.041    0.036 %        112.307 .. 112.485        0.048
     V (A^3)             852.8         2.2    0.263 %          847.9 .. 857.7          2.1
     zero (deg)        -0.0010      0.0058        -          -0.0137 .. 0.0117         0.0046
  sigma(V) = 2.25 A^3 (0.263 %) is propagated from the full covariance matrix, correlations included;
  with independent errors on the cell parameters it would be 1.52 A^3.
  largest correlations: c-zero -0.85, a-zero -0.84, b-zero -0.84, a-c +0.68, b-c +0.66
```

The zero shift is strongly correlated with all the lengths: at low angles a
zero shift and a change of the cell size move the peaks almost the same way.
Refining z therefore includes its uncertainty in σ(V), at the price of a
larger σ(V).

- **Zero refined** (default): σ(V) includes the uncertainty of the zero.
- **Zero fixed** (`--no-zero`, with the zero point measured on a standard
  and given on line 2 of the input): the σ's assume the zero is exact. The
  report then gives the sensitivity dV/dz, so you can add
  σ_V,zero = |dV/dz| · σ_z in quadrature. For the example, σ(V) drops to
  0.51 Å³ with the zero fixed, but an error of only 0.01° on the zero
  point changes V by −3.7 Å³ (dV/dz = −374 Å³/deg). At λ = 0.495 Å, with
  all the peaks below 9°, the zero point is the most important
  systematic error for the volume.

### Wavelength and detector distance

The cell lengths are exactly proportional to λ, and V to λ³. An
uncertainty σ_λ adds the relative error σ_λ/λ to a, b and c and 3σ_λ/λ to
V; the angles are not affected. Give it with `--wavelength-esd`. The report
then shows this systematic part separately and gives the total σ(V); the
table keeps the statistical σ's only.

With an area detector (such as the mar345 image plate), a relative error
ΔD/D of the sample–detector distance acts at low angles almost like the
same relative error of the wavelength: d ∝ λ·D, to within 2 % of the effect
for 2θ < 9°. To include it, give
`--wavelength-esd` = λ·√((σ_λ/λ)² + (σ_D/D)²).

For a **pressure series** fitted with an equation of state: a wavelength or
distance error common to all patterns rescales every volume by the same
factor. It changes V₀ but not V/V₀, so it does not affect K₀ and K′, and it
should not be added to the weight of each point. Use the statistical σ(V)
(including the zero, when the zero is refined) as the weight.

### Checks of robustness

- **Jackknife σ** (last column): the refinement is repeated n times,
  leaving out one peak each time, and
  σ_jack = √((n−1)/n · Σᵢ (θ₍ᵢ₎ − θ̄)²).
  It does not rely on the linear approximation or on equal errors for all
  peaks. For clean data it is typically 0–30 % larger than the
  least-squares σ. The report warns when σ_jack(V) > 2.5 σ(V).
- **Most influential peak**: the peak whose removal changes V the most,
  with that change in units of σ(V). The report warns when it exceeds 3σ: a
  wrong position or a wrong indexing of that peak is then likely. In
  simulations of clean data this never happened (2.2σ at the
  99th percentile).

### Validation

The σ's and intervals were checked by simulation. Exact peak positions
were generated for known cells, Gaussian noise was added, and the noisy
patterns were refined 400–1000 times. The table compares the σ(V) reported
by the program (mean) with the actual scatter of the refined V, and gives
how often the 95 % interval contained the true value (range over all the
parameters):

| case | peaks | n − p | σ(V) reported / scatter | 95 % intervals containing the true value |
|---|---|---|---|---|
| monoclinic P, the 17 reflections of the example, noise 0.0056° | 17 | 12 | 0.95 | 92–95 % |
| monoclinic P, zero fixed, noise 0.004° | 20 | 16 | 0.98 | 93–96 % |
| cubic F, noise 0.004° | 5 | 3 | 0.91 | 96 % |
| hexagonal P | 19 | 16 | 0.97 | 94–96 % |
| tetragonal I | 20 | 17 | 0.96 | 92–94 % |
| orthorhombic C | 20 | 16 | 0.95 | 92–95 % |
| triclinic P | 20 | 13 | 0.94 | 92–95 % |

σ(V) agrees with the true scatter to within 10 %, and the σ's of the
other parameters to within 15 % (at worst β of the monoclinic example,
0.86), slightly on the optimistic side. The 95 % intervals contain the true
value 91.5–96 % of the time.

As an independent check, on `examples/example_of_input.dat` the σ's are
close to those of the CELREF refinement made by the original McMaille 4.00
on the same data:

| | a (Å) | b (Å) | c (Å) | β (°) | zero (°) |
|---|---|---|---|---|---|
| pyMcMaille 5.0 | 0.016 | 0.0059 | 0.013 | 0.044 | 0.0062 |
| McMaille 4.00 (CELREF) | 0.018 | 0.006 | 0.013 | 0.05 | 0.006 |

### What the σ's do not include

- **Systematic position errors** that are not a constant zero shift:
  detector geometry (distance, tilt, centre), peak shifts from overlap or
  from non-hydrostatic stress in the diamond anvil cell. Errors that differ
  from peak to peak increase the residuals, and so the σ's. Smooth errors
  that mimic a change of cell size (like a distance error, see above) do
  not, and must be added separately.
- **The wavelength**, unless given with `--wavelength-esd`.
- **The indexing itself**: the σ's assume that the cell and the hkl
  assignment are correct. A misindexed peak within ±W/6 biases the cell;
  the jackknife and influence checks are there to reveal it.

### Where to find them

- **Report**: `a = 14.462(16)` notation in the cell lines, and the
  UNCERTAINTIES block of each detailed solution.
- **CSV table**: columns `esd_a` … `esd_gamma`, `esd_volume`, `esd_zero`,
  `n_lsq` (n), `n_param` (p), `dof` (n − p), `sigma_2theta` (s) and `t95`.
- **Results window**: the cell of the selected solution with its σ's, and
  V ± σ(V) with the 95 % interval. A cell edited by hand has no σ, because
  it is not refined.

## Command line options

| option | meaning |
|---|---|
| `-t N`, `--threads N` | number of threads (default: all cores) |
| `--seed S` | random seed, for reproducible runs with a given number of threads |
| `--top N` | number of best cells detailed in the report (default 3) |
| `--auto` | two-pass search: pass 1 with the parameters of the input file, then W, Nind and Rmax derived from the precision of the peak positions measured on the best cell, and pass 2 (see [Automatic choice](#automatic-choice---auto)) |
| `--no-gui` | do not open the results window at the end |
| `--time-limit SEC` | stop the searches after SEC seconds and write the results |
| `--nsol-stop N` | stop a run when the same cell has been found more than N times (McMaille behaviour; default 5; `0` = never stop early) |
| `--refine {lsq,mc}` | refinement of promising cells: `lsq` = least squares (default, fast); `mc` = the original Monte Carlo refinement |
| `--refine-margin M` | also refine proposals that index up to M peaks fewer than N − Nind (default 1 cubic/hexagonal/tetragonal, 2 orthorhombic, 3 monoclinic, 5 triclinic) |
| `--hkl {box,files}` | reflection lists: generated for the search box (default), or the original `*.hkl` files (`--hkl-dir DIR`) |
| `--chains N` | number of parallel Monte Carlo chains (default 4 per thread) |
| `--no-zero` | do not refine a zero shift in the final refinement: the zero point of the input is taken as exact, and the report gives dV/dzero |
| `--wavelength-esd DL` | uncertainty of the wavelength in Å; its systematic effect on the lengths and the volume is added in the report (see [Uncertainties](#uncertainties-of-the-refined-cells)) |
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

- **pyMcMaille (McMaille 5.0)**: © 2026 Samuele Fanetti, LENS – European
  Laboratory for Non-Linear Spectroscopy. Official repository:
  <https://github.com/borlongioffei/pyMcMaille>. The Python rewrite, the new algorithms, the results window and the
  uncertainty analysis are his work.
- **Original program**: McMaille 4.00, © 2002–2006 Armel Le Bail, the
  creator of McMaille. Program, manual and test files:
  <https://www.cristal.org/McMaille/McMaille-v4.html>. It was released under
  "the GNU General Public License as published by the Free Software
  Foundation" with no version number. By section 9 of GPL v2, the licensee
  may then choose any FSF version, and this derived work uses GPL v3 or
  later. The original copyright notice is kept in every source file.
- **Reference**: A. Le Bail, "Monte Carlo indexing with McMaille",
  *Powder Diffraction* **19** (2004) 249–254
  ([`McMaille.pdf`](McMaille.pdf) in this repository).
- **Comparison of indexing programs**: J. Bergmann, A. Le Bail, R. Shirley
  and V. Zlokazov, *Z. Kristallogr.* **219** (2004) 783–790.

## Development and use at LENS

This derived software, pyMcMaille (McMaille 5.0), is developed by
[Samuele Fanetti](https://lens.unifi.it/aboutus/profile/samuele-fanetti)
of the
[High Pressure Chemistry and Physics](https://lens.unifi.it/research/photonic-materials/-/high-pressure-chemistry-and-physics)
group at **LENS – European Laboratory for Non-Linear Spectroscopy**.

It is used to index powder diffraction patterns measured **at high pressure
in the diamond anvil cell**. The patterns are collected with a home-made
diffractometer built in our laboratory, which combines:

- a **Mo GeniX3D** X-ray microsource by
  [Xenocs](https://www.xenocs.com/solutions/products/x-ray-components/);
- a synchrotron-level detector, the
  **[mar345](https://marxperts.com/products/detectors/mar345s.html)**.

The official repository, where new versions and the issue tracker are, is
<https://github.com/borlongioffei/pyMcMaille>.
