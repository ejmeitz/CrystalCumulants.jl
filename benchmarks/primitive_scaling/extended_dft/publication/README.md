# Combined primitive-cell benchmark

This package combines the eight original primitive-cell measurements with ten new datasets, including Ca2NH: 18 materials total. Historical timings are copied byte-for-byte; no timing is normalized by atom count, worker count, or irreducible wavevectors. Conventional LJ/SW cells, unstable KTaO3 and unstable LiRhO2 are excluded.

The current figure is `figures/total_time_peak_memory.pdf` (also SVG and PNG). Both panels use logarithmic atom-count and vertical axes. Left: mean total F1+F2 wall time, with sample standard deviation of three matched repetition totals (F1 and F2 are timed separately). Every accepted run is retained, including slow F1 repetitions. Right: maximum recorded whole-process resident memory in decimal GB (1 GB = 10^9 bytes). Shared color represents N_IBZ. Selected materials are labeled, including the three paper systems and both 16-atom cases. Some markers overlap, especially the almost identical 16-atom memory values. The legacy F1/F2-only figures, if present, are superseded.

Each case uses the same reviewed F1/F2 kernel source, 15 x 15 x 15 full mesh, 40 Julia workers, one BLAS thread and three warmed repetitions. The process CPU mask covers 40 physical cores, as in the original campaign; workers are not individually pinned. Each case must pass an idle-node check before starting. Internal Fourier transforms, contractions, thermal sums, preparation and allocations are timed. IFC loading, phonon construction, occupation precomputation and compilation are excluded. F/S/Cv are computed together, matching the existing measurements. Error bars are sample standard deviations of three deterministic timings, not statistical free-energy uncertainties.

The original cases and the two smallest additions (BeTe and CaF2) have explicit classical/quantum reference parity checks on a 3^3 mesh. Larger additions reuse the unchanged, previously validated implementation without new reference runs, at the user's request. Every new set has verified input hashes and a full 15^3 harmonic-spectrum check. All timed outputs must be finite and consistent with warmup values; accepted timings have at most 0.001 s reported compilation, with actual values preserved in the records.

The new force fits use initial short-range cutoffs, not physically converged free energies. Published IFCs retain their authors' interaction ranges. The data record IFC3/4 block counts because those, N_IBZ, and primitive-cell size all affect runtime. Dashed power-law fits are descriptive trends across heterogeneous datasets, not asymptotic algorithmic complexity measurements.

## Replot

Run `python plot.py` with Python 3.11+, NumPy and Matplotlib. All plotting inputs are in this folder. `style.json` controls typography, dimensions and label offsets; vector PDF/SVG and 300 dpi PNG figures go in `figures/`. Optional `--guide-power 4` draws a fixed fourth-power guide; `--no-guide` omits the trend. `summary.json` records means, spread, exponents and weighting sensitivity. Replotting invalidates the delivered SHA256 manifest until it is rebuilt.

gpu02 directory: `/home/emeitz/repos/cumulant-scaling-20261209/extended_dft/publication/`.
Source provenance and full IFC validation are in `../final/` and the material folders. `evidence/` records node-idleness checks, hardware, source hashes and the combined measurement audit.

## Memory measurements

`memory_summary.md` reports each material's maximum saved Linux VmHWM (peak resident set) in decimal GB; `memory_summary.json` also retains GiB and bytes. Every raw timing record also saves VmRSS after the call and Julia's allocated_bytes during the call. VmHWM is a whole-process high-water mark including setup, compilation, any reference checks, warmup, and both kernels; it cannot be attributed independently to F1 or F2. The process uses shared-memory Julia workers, so do not multiply its resident memory by 40. Julia allocated_bytes is cumulative allocation traffic, not peak memory. Virtual memory reservation (VmPeak) is not the RAM footprint being reported.

Suggested caption: Computational cost of the F1+F2 calculation on a fixed 15 x 15 x 15 full reciprocal-space grid using 40 Julia workers. (a) Mean combined wall time, with error bars showing the sample standard deviation of three warmed repetitions. The dashed line is a descriptive power-law fit across the materials, not a claim of asymptotic complexity. (b) Peak recorded process resident memory, including setup and warmup, in decimal GB. Color denotes the number of irreducible grid points. Selected materials are labeled; all 18 data points are retained. Compilation is excluded from the timed calls. The kernels also compute the corresponding entropy and heat-capacity terms.
