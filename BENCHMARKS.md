# Benchmarks

Benchmarks of [pyMcMaille](https://github.com/borlongioffei/pyMcMaille)
(McMaille 5.0, by Samuele Fanetti) against the original FORTRAN McMaille 4.00
by Armel Le Bail.

All tests were run on a 2-core cloud machine. FORTRAN McMaille 4.00 was
compiled with `gfortran -std=legacy -O2` (single processor version).

## 1. The provided example (`examples/example_of_input.dat`)

Monoclinic, constrained box, λ = 0.49499 Å, 19 peaks, Ntests = 9×10⁷.

With the default early stop (a cell found more than 5 times), both programs
stop after a few thousand trials and find the same cell:

| | a | b | c | β | V | indexed |
|---|---|---|---|---|---|---|
| FORTRAN (CELREF) | 14.469(18) | 5.499(6) | 11.604(13) | 112.36(5) | 853.8 | 17/19 |
| pyMcMaille | 14.473(16) | 5.501(6) | 11.604(13) | 112.34(4) | 854(2) | 17/19 |

Throughput with the early stop disabled, so that the same work is compared:

| program | trials/s |
|---|---|
| FORTRAN, 1 core | 5 900 |
| pyMcMaille, `--refine mc --hkl files`, 1 thread | 9 900 |
| pyMcMaille, `--refine mc`, 2 threads | 32 500 |
| pyMcMaille, defaults, 2 threads | 227 000 |

The 9×10⁷ tests of the input file, without early stop, would take about
4 h with the FORTRAN code and about 7 min with pyMcMaille.

## 2. Black box mode on synthetic patterns

Patterns of 20 lines (Cu Kα1) were generated with
`examples/make_synthetic.py` for one or two cells of each crystal system and
lattice type, and run in black box mode (`Ngrid = -3`, all systems except
triclinic). A test counts as solved when the rank-1 cell is the true
lattice in the true crystal system.

### 2a. Clean data (σ = 0.003°)

pyMcMaille solved **10/10** in 0.6 to 7.2 s each (2 threads).

### 2b. Noisy data: σ(2θ) = 0.01° and 2 impurity peaks per pattern (seed 11)

pyMcMaille ran with **1 thread**, so the times compare directly with the
single-core FORTRAN code (the FORTRAN run used the other core at the same
time).

| case | true cell | pyMcMaille rank 1 | time | FORTRAN suggestion | time |
|---|---|---|---|---|---|
| cubF | cubic F 8.082 | cubic F 8.0818 | 11.5 s | rhombohedral R 5.716/13.993 (same lattice, lower symmetry) | 83 s |
| cubP | cubic P 4.123 | cubic P 4.1229 | 8.0 s | cubic **I** 4.1230 (wrong lattice) | 60 s |
| hexP | hexagonal 6.312/9.813 | hexagonal P 6.3108/9.8126 | 67.5 s | not finished after 20 min | > 1200 s |
| rhoR | rhombohedral 4.990/17.061 | rhombohedral R 4.9887/17.0609 | 27.0 s | not run* | |
| tetI | tetragonal I 5.614/12.326 | tetragonal I 5.6131/12.3248 | 24.8 s | not run* | |
| tetP | tetragonal P 7.115/4.623 | tetragonal P 7.1124/4.6231 | 43.9 s | not run* | |
| ortP | orthorhombic P 11.028/3.420/10.028 | orthorhombic P (axes permuted) | 47.5 s | not run* | |
| ortC | orthorhombic C 6.214/9.817/7.406 | orthorhombic C (a,b swapped) | 58.2 s | not run* | |
| monP | monoclinic P 10.389/18.822/6.822/106.48 | monoclinic P 10.376/18.810/6.815/106.39 | 13.4 s | not run* | |
| monC | monoclinic C 12.11/5.623/8.312/101.52 | monoclinic C 12.108/5.621/8.306/101.51 | 42.8 s | not run* | |

\* The FORTRAN black box runs on noisy data take tens of minutes per
pattern, so the comparison was stopped after the hexagonal case.

pyMcMaille solved **10/10**, every time with the correct crystal system and
Bravais lattice, and with the two impurity peaks left unindexed.

## 3. Triclinic (manual mode)

The test-6 cell of the McMaille distribution (7.6256, 5.5093, 5.1169 Å,
89.83, 74.98, 62.44°), 25 lines:

* box ±0.4 Å / ±3°: found in 13 000 trials (0.2 s), reported as the
  reduced cell 5.117, 5.510, 7.045 Å, 106.34, 106.16, 90.17°;
* wide box (a 4–9, b and c 4–7 Å, angles over 20–30° ranges), 3×10⁶
  trials (3–4 s per run): found in 2 of 6 seeds with the default refine
  margin of 5, and in 1 of 6 seeds with margin 0.  Wide triclinic
  boxes need many more trials, as the McMaille manual warns; at
  ~0.8×10⁶ trials/s here, 10⁸ trials take about 2 minutes.

## Reproducing

```bash
python examples/make_synthetic.py t.dat --cell 6.214 9.817 7.406 90 90 90 \
       --centring C --noise 0.01 --impurities 2 --seed 11
mcmaille t --seed 11 -t 1
```
