# Eight-atom SW silicon: optimized F1/F2

The user reauthorized the eight-atom benchmark after the reciprocal-space F1/F2
algorithm and type-stability changes. The original unoptimized full-grid run
remains held; its earlier pilot extrapolations are not measured baselines.

## Input and protocol

- Eight-atom conventional diamond cell, remapped from the existing SW silicon
  1600 K primitive-cell IFCs. Spglib still identifies two true primitive atoms,
  while the kernels use all eight supplied atoms and 24 phonon branches.
- Full 15x15x15 grid in the supplied cell's Brillouin zone: 3375 full points and
  120 irreducible points. No atom-count or IBZ normalization of wall time.
- 40 Julia workers on physical-core affinity 0-39; one BLAS/OMP thread.
- Three accepted repetitions each of F1 and F2. Kernel order reverses for the
  middle repetition. Input loading, phonons and occupations are outside timing;
  covariance/scaled-eigenvector preparation, Fourier transforms, contractions,
  allocations, and fused S/Cv remain inside the measured calls.
- Compilation must be <=1 ms or <=0.1% of measured wall time; otherwise the
  record is discarded as warmup and retained separately.

## Validation

The unchanged kernel source hashes must match the previously validated
`f1_type_stable` and `f2_mode_transform` snapshots before launch. The node must
be at least 99% CPU idle with no GPU compute processes.

The remapped harmonic spectrum is checked against folded primitive spectra.
Both 3^3 and 15^3 meshes must have no negative modes and exactly three skipped
Gamma translations. Each optimized kernel is compared with its frozen original
routine on 3^3 in classical and quantum modes at 1600 K. The full-grid outputs
must be finite and reproducible across repetitions.

No full-grid original eight-atom result exists, so full-grid parity with the
original implementation is not claimed. Correctness rests on the small-grid
same-cell comparisons and the previously validated smaller-cell tests.

## Results

All 12 small-grid original-versus-optimized assertions passed, with maximum
relative error 4.39e-15 across F/S/Cv. Full-grid outputs were finite and agreed
across repetitions. No timing was discarded for compilation.

| Kernel | Repetitions (s) | Mean +/- sample SD (s) |
| --- | --- | --- |
| F1 | 58.1694, 68.4504, 79.8607 | 68.8268 +/- 10.8506 |
| F2 | 32.6888, 32.9133, 33.0293 | 32.8771 +/- 0.1731 |

Mean combined F1+F2 wall time is 101.7040 s. F1 showed substantial variation
and an upward trend across these three calls; its cause was not profiled.
No competing compute job was observed during the run. The node was idle both
before and after the campaign. Both kernels retained exactly 24 modes and
120 IBZ points on the full 15^3 grid.

Whole-process peak resident memory was 2,526,367,744 bytes (2.35 GiB).
Cumulative allocations averaged 3.401 GB for F1 and 0.234 GB for F2 per call.
The run used the already validated source without implementation changes.

## Files

Remote directory:
`/home/emeitz/repos/cumulant-scaling-20261209/optimizations/eight_atom_optimized`.
The Julia environment and source are reused unchanged from sibling
`f1_type_stable/julia` and `f1_type_stable/vendor/LatticeDynamicsToolkit.jl`.

`launch.py` detaches the run; `run_idle.py` checks idleness and source hashes;
`benchmark.jl` validates and times; `progress.py` summarizes current state.
`runs/results.toml` is checkpointed after each validation/timing. Completed
results are copied to `final/results.toml`, separated from the run directory.
`idle_check.json` and `benchmark.log` retain setup evidence and diagnostics.

Per-call `process_memory_bytes` records Linux VmRSS and VmHWM after the call.
VmHWM is the whole process's cumulative resident-memory high-water mark,
including validation/setup, not a per-kernel peak. `allocated_bytes` is a
cumulative allocation total, not resident memory.
