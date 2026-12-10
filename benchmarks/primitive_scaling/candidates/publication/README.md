# Publication figures: primitive-cell F1/F2 cost

This folder is self-contained for replotting: eight primitive-cell datasets, plotting code and style settings, vector/raster figures, fit summaries, and validation evidence. Conventional LJ argon, conventional eight-atom silicon and CsPbBr3 are excluded. Historical measurements are preserved outside this publication folder.

Location on gpu02:

`/home/emeitz/repos/cumulant-scaling-20261209/candidates/publication`

## Reproduce or edit

Requires Python 3.11 or newer, NumPy and Matplotlib. No Julia, TDEP, IFC files, cluster connection, LaTeX installation, or other repository files are needed to replot.

```bash
python -m pip install -r requirements.txt
python plot.py
```

On gpu02, `/home/emeitz/repos/neon-ti-sweep-20261209/.venv/bin/python` already has the dependencies. To reproduce its exact plotting package versions elsewhere, use `requirements.lock.txt` instead of `requirements.txt`.

Edit `style.json` for typography, marker size and figure dimensions; edit `plot.py` for labels and plotting logic. The style follows the paper's cumulant panels: DejaVu Sans, viridis, black boxed axes, inward ticks, bold panel letters and large markers. Method comments are kept in this README/caption, outside the figure. PDF and SVG outputs are vector graphics; PNGs use 300 dpi.

```bash
python plot.py --guide-power 2  # fixed N^2 reference, fitted vertical offset
python plot.py --guide-power 4  # optional N^4 reference, not a fitted exponent
python plot.py --no-guide      # measured points only
python plot.py                 # restore default empirical trend
```

Replotting updates `figures/` and `summary.json`. The delivered `sha256.json` fingerprints the distributed files and becomes stale after edits/regeneration.

## Trend definition

Default dashed curves fit `log(t) = log(A) + p log(N)` by unweighted least squares across the eight material means, one observation per material. Raw times are not divided by N, N_IBZ or worker count.

| Kernel | A (seconds) | p | Rounded figure label |
|---|---:|---:|---|
| F1 | 1.258123 | 2.361704 | N^2.4 |
| F2 | 1.641473 | 1.935665 | N^1.9 |

Curves use the full exponents; labels are rounded to one decimal. These describe heterogeneous datasets: N_IBZ, IFC cutoffs and interaction counts also vary, and only one material has eight atoms. The fits do not establish an asymptotic algorithmic exponent. As a weighting sensitivity check, equal weight per distinct cell size gives p = 2.54 and 2.09. Both calculations are saved in `summary.json`. Error bars describe timing spread, not fitted-exponent uncertainty.

## Suggested manuscript caption

**Computational cost of (a) F1 and (b) F2 versus the number of atoms N in the primitive cell.** Colors indicate the number of irreducible wavevectors N_IBZ on a fixed 15 x 15 x 15 full grid. Measurements use 40 physical CPU workers and one BLAS thread. Symbols and error bars show the mean and sample standard deviation of three warmed runs; all accepted measurements reported zero compilation time. Dashed lines are empirical power-law fits to the eight material means in log-log space (p = 2.36 and 1.94), provided as guides to the observed trend. The kernels also evaluate S and Cv. Times include internal preparation, Fourier transforms and allocations, and exclude file loading, phonon construction, occupation precomputation and compilation. The fitted slopes describe these heterogeneous datasets rather than an isolated asymptotic scaling law.

## Data and validation

`data/*.toml` contains complete measurements, input/source hashes, warmups and reference comparisons. `summary.json` contains all means, standard deviations and trend fits; `evidence/` contains the selected-case audit, node checks, hardware and fitting/conversion evidence.

All eight datasets passed classical/quantum F/S/Cv comparison against original reference kernels on a 3^3 grid and a 15^3 harmonic-spectrum check (zero negative modes, three acoustic modes excluded). The optimized source is pinned by hashes in the data and audit; replotting has no dependency on those sources.

SnSe F1 has substantial timing scatter (240.83, 360.25, 334.07 s), with zero compilation and at most 0.122 s GC. All runs are retained; the cause is not established here. beta-Zr's force-fit residual is large; these IFCs are timing inputs, not a physically converged thermodynamic model. Physical cutoff convergence is not claimed for the new fits. No benchmark calculations were rerun for this figure revision.
