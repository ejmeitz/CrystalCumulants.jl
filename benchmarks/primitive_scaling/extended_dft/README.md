# Extended DFT IFC inputs

Scope: prepare additional genuine primitive-cell inputs for the existing 15 x 15 x 15 F1/F2 benchmark. This stage does not run or change that benchmark.

GPU working directory: `/home/emeitz/repos/cumulant-scaling-20261209/extended_dft/`.
Curated inputs and validation reports are in `final/`; raw downloads and fit attempts remain separate.

Outcome on 2026-12-10: nine sets pass the input/harmonic checks, covering 2, 3, 4, 6, 8, 10, 14 and 16 atoms. The KTaO3 fit is held out: 324 negative-frequency modes on the full grid, minimum -1.75058 THz. This establishes a problem with this fitted harmonic reference, not its physical cause. Its diagnostic report is included but its IFCs are not promoted into the final handoff. No benchmark timings have been added.

## Published IFCs

BeTe (2), CaF2 (3), Cu3VSe4 (8), CuAlSe2 (8), Rb2AlTlH6 (10), and MgAl2O4 (14) all occur in the two archives of [Li et al., Zenodo 17247230](https://doi.org/10.5281/zenodo.17247230). The source uses VASP/PBEsol and CSLD for higher-order IFCs; see the [paper](https://arxiv.org/html/2507.11750v2). Source files are CC BY 4.0. Use the paper and dataset citations when publishing these timing points.

The published MD5 checksums are verified before extraction. `inspect_zenodo.py` copies only regular files for explicitly selected material IDs, records SHA256 hashes, and retains tar member lists. Cu3VSe4 is indexed as VCu3Se4, mp-21855; CuAlSe2 as AlCuSe2, mp-8016.

`convert_zenodo.py` uses the bare HA `FORCE_CONSTANTS_2ND`, not the SCPH file. Phonopy reconstructs the exact supercell ordering from the supplied primitive POSCAR and sc.txt. Degenerate shortest images receive equal shares of IFC2. Sparse IFC3/4 blocks preserve every supplied translation and Cartesian component with no cutoff truncation or factorial adjustment. Units are eV/angstrom^order; translations in the source anharmonic files are Cartesian angstrom. See the [FourPhonon manual](https://github.com/FourPhonon/FourPhonon/blob/main/Manual.md).

Conversion checks compare four dynamical matrices with Phonopy, verify all adjacent tensor permutations and acoustic sums, and generate 72 coefficient probes per material for the independent Julia reader. No potential calculations or force fitting are done for these six sets.

## New fits to existing DFT forces

`sources.json` lists the NIMS material pages. Downloaded `raw/provenance.json` files record the exact training-file URL, compressed hash, author and CC BY 4.0 attribution. Only the original VASP training YAML is used, never the MLP evaluation data. NIMS intermittently returned HTTP 504 on 2026-12-10; bounded retries eventually fetched the four required training datasets.

`prepare_nims.py` validates the primitive count, supercell matrix, finite displacement/force/energy arrays, and same-species primitive mapping. Cartesian axes and atom order are preserved. Every tenth snapshot is withheld: 180 training and 20 held-out snapshots per material.

These are random displacement force fits, not finite-temperature sTDEP results. Temperature and time fields in the TDEP metadata/statistics file are required placeholders; energies are the original DFT values. Fits use forces only and omit NAC. The initial integer-column formatting failure for LiYS2/Li4NCl is preserved in `fit/initial`; corrected successful attempts are in `fit/integer_stat`.

| Material | Primitive atoms | Requested rc3 (A) | Requested rc4 (A) | MPI ranks used |
|---|---:|---:|---:|---:|
| LiYS2 | 4 | 4.1 | 3.2 | 8 |
| KTaO3 | 5 | 4.1 | 3.2 | 8 |
| Li4NCl | 6 | 3.4 | 2.9 | 8 |
| CuSbS2 | 16 | 3.4 | 2.9 | 40 |

The fourth-order choices are initial short-range cutoffs selected after inspecting neighbor distances and supercell inradii. They include the nearest bonding environments but are not a physical cutoff convergence study. Requested rc2=100 A delegates the available harmonic range to TDEP. Reports separately record actual maximum stored cluster diameters. Published IFCs retain the authors' ranges. These varying interaction counts must accompany interpretation of overall timing versus primitive-cell size.

`check_fit.py` independently evaluates the polynomial forces, including the 1/2 and 1/6 force prefactors, on all 20 held-out snapshots. It reports training diagnostics, held-out RMSE/R2, tensor symmetries, nonzero IFC4, equation counts and parameter counts. TDEP does not print an explicit numerical rank or condition number; equation/parameter counts alone do not establish rank. These checks support timing-input use, not quantitative free-energy predictions.

`validate_inputs.jl` checks all sets using the reviewed LDT runtime environment: primitive counts, finite tensors, coefficient probes with unit conversion, and the complete 15^3 harmonic mesh. Readiness requires zero negative modes and only the three Gamma acoustic zero modes, plus a small harmonic sum-rule residual. There is no frequency clipping or artificial stabilization by this pipeline.

## Reproduction on gpu02

Python: `/home/emeitz/repos/neon-ti-sweep-20261209/.venv/bin/python`.
TDEP Julia environment: `../julia`.
Validation Julia environment: `../optimizations/branch_validation/julia`.

1. Run `stage_nims.py MATERIAL` for original DFT data, or place the two checksum-verified Zenodo archives in `zenodo/raw` and run `inspect_zenodo.py`.
2. Run `prepare_nims.py MATERIAL` then `julia --project=../julia fit_tdep.jl MATERIAL ATTEMPT 40` for a new fit, or `convert_zenodo.py MATERIAL` for published IFCs. Existing attempts are protected against overwriting.
3. For a fit, run `check_fit.py MATERIAL`. Run `julia --project=../optimizations/branch_validation/julia validate_inputs.jl MATERIAL` with four Julia threads for either route.
4. Run `package_inputs.py` to refresh the curated handoff and its checksum manifest.

Set OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. Before future benchmark timings, perform kernel reference-parity checks, full warmup, and the existing idle-node checks; use 40 workers only when that next stage is requested.

## Deferred high-symmetry 16-atom addition

LiRhO2 (mp-14476, Fd-3m) is selected as the next point: 16 genuine primitive atoms and N_IBZ=120 on the same 15^3 grid. Both archive member inventories contain its published IFC2-4, so no new DFT force fit is required. The source is the same Zenodo dataset above.

`defer_lirho2.py` runs locally on Windows, checking completion every five minutes. It makes no remote writes until all nine current cases and their finalizer have completed and exited. The local machine must remain awake and connected to the VPN until dispatch. State is recorded in `lirho2_dispatch_status.json`; it stops after 24 hours or a failed prior finalizer.

After that gate, `prepare_lirho2.py` runs on gpu02. It checks idle CPU, verifies archive hashes, extracts only mp-14476, preserves source provenance, converts IFCs, and requires the full-grid harmonic and coefficient checks to pass. It then curates `final/LiRhO2` and runs three warmed repetitions with 40 workers using the unchanged validated kernels and existing idle-node checks. Large-system reference sums are skipped under the established validation policy. Results go to `timings/LiRhO2.toml`; peak process memory is retained in the usual timing records. The existing publication package is preserved; include this case when revising the total-time/peak-memory figure.

LiRhO2 subsequently failed the full-grid harmonic gate: eight negative modes, minimum -0.315359 THz; coefficient and conversion checks passed. It was not benchmarked. Its diagnostic files remain intact. The authorized alternative Ca2NH (mp-24119, also 16 atoms and N_IBZ=120) uses the same workflow via `prepare_lirho2.py Ca2NH`, with its own source, prepared, final and timing directories. No unstable frequencies are clipped or stabilized by this workflow.
