# Additional IFC timing datasets

**Current paper figure:** [publication/README.md](publication/README.md) contains
the self-contained eight-primitive-cell package, plotting code and camera-ready
figures. The conventional LJ point has been removed. The nine-case outputs
described below are the preserved historical campaign, not the current figure.

Prepared 2026-12-09. Four strong candidates and one conditional candidate are staged on gpu02 at:

`/home/emeitz/repos/cumulant-scaling-20261209/candidates`

Execution complete: all nine cases passed reference parity, harmonic-spectrum checks and the final timing audit. Both missing IFC2-4 fits completed successfully. The campaign used the final validated kernels, 40 physical CPU workers, and three warmed repetitions; all accepted timings reported zero compilation. It includes beta-Zr, MgO, LiCoO2, SnSe and the existing LJ Ar primitive/conventional, SW Si primitive, GaN and LJ Ne inputs. Conventional eight-atom SW silicon is excluded and CsPbBr3 is deferred. See [final/RESULTS.md](final/RESULTS.md) for measurements and limitations, and [final/F1_F2_scaling.png](final/F1_F2_scaling.png) for the combined figure. Results live separately from `runs/` and fitting inputs; `selected_ifc_benchmark_final.zip` packages the final figures and compact evidence.

## Feasibility

Counts below use the supplied primitive structures, a full Gamma-centered 15 x 15 x 15 grid and time reversal. N_IBZ is measured, not inferred from atom count.

| Candidate | Primitive atoms | Space group | N_IBZ | State and next step |
|---|---:|---|---:|---|
| beta-Zr | 1 | Im-3m (229) | 120 | IFC2-4 fitted; harmonic and acoustic-sum checks passed. Source has 2,048 force/position frames for 128 atoms. |
| MgO | 2 | Fm-3m (225) | 120 | Consistent nonpolar IFC2-4 fitted; harmonic and acoustic-sum checks passed. Source has 1,200 frames for 216 atoms. |
| LiCoO2 | 4 | R-3m (166) | 344 | Converted published IFC2/3/4 to TDEP; conversion, spectrum, reference parity and full-grid benchmarks passed. |
| SnSe | 8 | Pnma (62) | 512 | Exported IFC2/3/4 from published sixth-order hiPhive model; conversion, spectrum, reference parity and full-grid benchmarks passed. |
| CsPbBr3 | 10 | P4/mbm (127) | 288 | Deferred by user. Structure, NEP3 model and DFT database remain staged; no force generation or fitting. |

Prioritize LiCoO2 and SnSe, then beta-Zr and MgO. These provide four additions without new DFT calculations. CsPbBr3 is a useful fifth if its soft-mode/stability checks succeed. Together with existing LJ, SW and GaN cases, these vary both primitive atom count and symmetry; neither atom count nor N_IBZ alone predicts runtime. Interaction-list lengths and cutoffs also affect total cost.

## Sources and provenance

- [TDEP tutorials](https://github.com/tdep-developers/tdep-tutorials/tree/d627fc6635785a7ac028cb837b5fb280ca70f1b9): beta-Zr from `03_thermodynamics/example_Zr/a3.61_1300K/iter.012`, MgO from `04_thermal_conductivity/convergence_tests/input_MgO`.
- [FourPhonon LiCoO2 inputs](https://github.com/FourPhonon/FourPhonon/tree/5b814b337e03e72907a15a2c953723171fba7102/Example-LiCoO2/input): published second-, third- and fourth-order constants.
- [SnSe hiPhive model](https://zenodo.org/records/7915677): `fcp_SnSe_new.fcp`, compatible with hiPhive 1.x. Derivatives through fourth order are extracted without fitting. Fifth/sixth-order terms are not used by these kernels.
- [CsPbBr3 models and database](https://zenodo.org/records/7454224): pinned record 7454224, CX NEP model and tetragonal structure. This is a potential-based route, not a completed fit.
- [CSLD fallback collection](https://zenodo.org/records/17247230): only the small material index is staged. Large IFC archives have not been downloaded or audited.

`sources.json` pins Git revisions/blob checksums and available publisher checksums. Each case has a `download_manifest.json` with downloaded SHA256 values. Raw inputs and converted large files live on gpu02 and are excluded from Git; compact inspections and validation summaries are tracked here.

## Conversion checks already completed

**LiCoO2:** the current [McGaughey-Lab converter](https://github.com/McGaughey-Lab/ifc_converter) at `ab856a8f3b13d789184a6537562ffe605bbf0c99` supplies ShengBTE IFC2/3 readers and TDEP IFC2/3/4 writers. `convert_licoo2.jl` adds the missing FourPhonon IFC4 reader. An isolated source snapshot/environment was used; the user's existing converter checkout was not changed. All 18,027 round-trip assertions passed (dense IFC2, sparse IFC3/4 indices, lattice vectors and tensors). The 15^3 harmonic check found zero negative modes, only three acoustic modes skipped, and relative IFC2 acoustic-sum residual 8.51e-16. Interaction blocks: 602 / 1,372 / 4,636 for orders 2 / 3 / 4. The supplied CONTROL requests nonanalytic corrections but lacks Born/dielectric arrays; the prepared files are explicitly nonpolar.

**SnSe:** `convert_snse.py` preserves lattice images and tensor permutations when exporting sparse TDEP files. Sixty-four blocks per order agree with hiPhive's independent supercell mapping (maximum absolute errors 0, 0, 4.44e-16). The 15^3 harmonic check found zero negative modes, only three acoustic modes skipped, and relative IFC2 acoustic-sum residual 7.09e-16. Interaction blocks: 664 / 7,280 / 7,600. This supplies a genuine eight-atom primitive-cell point without retaining conventional silicon.

Historical `conversion_summary` status fields describe the conversion stage; `harmonic_check.toml` files record the subsequent spectrum checks. The completed reference comparisons and full-grid timings are recorded separately in `final/<case>.toml`.

## Fitting recipes and execution

The beta-Zr fit completed in 71.8 s and MgO in 245.7 s on eight MPI ranks. Both produced finite, nonzero IFC2/3/4 and passed the 15^3 harmonic spectrum (zero negative modes, exactly three acoustic modes excluded) and IFC2 acoustic-sum checks. Detailed evidence is in each case's `fit_validation.toml`. beta-Zr's normalized force residual is large (about 0.863 through fourth order), so this set is accepted as a timing input, not a quantitatively converged thermodynamic model. MgO's corresponding residual is about 0.0642. No physical cutoff convergence is claimed. TDEP did not report a rank failure; the printed overdetermination counts are not an explicit numerical-rank measurement.

`fit_candidates.json`, `prepare_fits.py` and `fit_tdep.jl` define initial recipes. Cutoffs are starting choices based on neighbor shells, not converged physical cutoffs.

| Candidate | IFC2 / IFC3 / IFC4 cutoffs (A) | Frame stride | Selected frames | MPI ranks |
|---|---|---:|---:|---:|
| beta-Zr | 100 / 5.2 / 3.7 | 4 | 512 | 8 |
| MgO | 100 / 4.4 / 3.2 | 2 | 600 | 8 |
| CsPbBr3 | 7.5 / 4.5 / 3.8 | 1 | 512 planned | 8 |

The oversized 100 A IFC2 request lets TDEP use the supercell-supported maximum; it does not imply 100 A independent force information. Check rank/sample sufficiency and acoustic sum rules, then the full-grid harmonic spectrum and small-grid F1/F2 reference agreement before admitting a case to timing. Fits may need more frames or adjusted cutoffs.

beta-Zr's raw metadata contains the temperature sentinel -314.15. Only the fitting working copy is set to 1300 K, from the published directory label; raw data remain unchanged. This is a thermally stabilized phase, so a bare zero-temperature BCC reference is not interchangeable with the fitted one.

MgO will use a nonpolar force-only fit for consistency with the timing scope. The original published inputs remain in `raw`; this is not a validated polar thermodynamic model.

CsPbBr3's database has 640 force-bearing structures, spanning multiple phases, volumes and cell sizes. Grouping by atom count and cell (rounded to six decimals) gives 545 groups, with at most five frames in a fixed-cell group. The tetragonal 120-atom data contain 28 frames across six volumes. We should not treat the entire database as one fixed-cell TDEP trajectory. `generate_cs_nep.py` instead prepares a reproducible recipe for 512 paired random displacements at 0.02/0.04/0.08 A, in a 2 x 2 x 3 supercell (120 atoms). No forces have been generated. Calorine's CPUNEP dependency is not installed/tested in this preparation environment. Random displacements and a nominal metadata temperature are not a thermal ensemble or proof of phase stability; a finite-temperature dataset may be needed if the fitted harmonic spectrum is unstable.

## Scripts and environments

Commands below reproduce preparation steps. On gpu02:

```bash
cd /home/emeitz/repos/cumulant-scaling-20261209/candidates
PY=/home/emeitz/repos/neon-ti-sweep-20261209/.venv/bin/python
JULIA=/home/emeitz/.juliaup/bin/julia
$PY stage.py
$PY inspect_sources.py
$PY convert_snse.py
$JULIA --project=converter_julia convert_licoo2.jl
$PY inspect_licoo2.py
$JULIA --threads=4 --project=../optimizations/branch_validation/julia check_harmonics.jl LiCoO2 SnSe
$PY prepare_fits.py
$PY generate_cs_nep.py  # recipe only; no force evaluations
```

Python preparation used numpy, ASE 3.29, spglib 2.7 and hiPhive 1.5. Julia is 1.13.1. The existing isolated benchmark validation environment supplies LatticeDynamicsToolkit; `converter_julia` separately supplies ForceConstantConversion and StaticArrays. To recreate the converter snapshot in a fresh candidate folder:

```bash
git clone --filter=blob:none --no-checkout https://github.com/McGaughey-Lab/ifc_converter.git vendor/ifc_converter
git -C vendor/ifc_converter sparse-checkout set src
git -C vendor/ifc_converter checkout ab856a8f3b13d789184a6537562ffe605bbf0c99
$JULIA setup_converter.jl
```

Explicit fitting commands used after checking node availability:

```bash
$JULIA --project=../julia fit_tdep.jl beta_Zr
$JULIA --project=../julia fit_tdep.jl MgO
```

CsPbBr3 is deferred: do not run its generation or fitting scripts. Its files remain staged for a possible future study.

`validate_fit.jl` checks new fits and promotes passing files into `prepared/`. `benchmark_selected.jl` checks classical and quantum F/S/Cv agreement with the original reference kernels on a 3^3 grid, checks the full 15^3 spectrum, explicitly warms each full-grid kernel, and records three repetitions with at most 1 ms compilation per accepted call. Internal covariance/mode preparation, transforms and allocations are included; input loading, phonons, occupation precomputation and compilation are excluded. These deterministic repeats are timing repetitions, not stochastic seeds. `run_selected.py` enforces source hashes and an idle-node check before every case. No per-worker pinning was added; the existing process mask spans physical CPUs 0-39, with one BLAS thread.

```bash
$PY launch_work.py benchmark  # refuses to overwrite completed final case files
$PY progress_selected.py
$PY plot_selected.py
$PY archive_selected.py
```

To resume a future interrupted campaign, pass only unfinished case names to `launch_work.py benchmark`. The existing neon set was added after the initial eight-case queue started and was run separately at its end. Figures report raw wall time with sample-standard-deviation bars and N_IBZ colors. The abscissa is atoms in the benchmark cell: the four-atom conventional LJ point is marked separately because its true primitive cell has one atom. The final zip contains figures, timing records and compact validation/provenance evidence; large IFC files stay under each case's `prepared/` directory. SnSe F1 showed 20.1% timing SD despite zero reported compilation and negligible GC; all three repetitions are retained. No cause for that variation is established here.
