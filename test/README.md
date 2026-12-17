# Thermodynamic regression tests

Run `using Pkg; Pkg.test("CrystalCumulants")` in a Julia environment with
CrystalCumulants and its matching LatticeDynamicsToolkit checkout developed.
For the batched implementation, use LatticeDynamicsToolkit's
`codex/separable-q-batches` branch. The tests require the LAMMPS lj/cut and sw
pair styles and use one Julia worker for the estimator.

| System | Temperature | Statistics | Archive |
| --- | ---: | --- | --- |
| LJ neon | 14 K | Quantum | LJ_Neon.tar.gz |
| LJ argon | 80 K | Classical | LJ_Argon.tar.gz |
| SW silicon | 1600 K | Classical | SW_Silicon.tar.gz |

- Harmonic values use the first column of each archived `*_mean.txt`
  on the original 30³ grid. The absolute tolerance accounts for seven decimal
  places in those files.
- For the 5³ cumulant grid, rows 2 and 3 of the reference tables in
  `fixtures/` give the separate quartic and cubic contributions to F, U, S
  and Cv. The archive's cumulant columns use the larger production grid.
- Only the classical argon test checks the sampled offset. The reference
  comes from the 100,000-configuration row of
  `LJ_ANALYTICAL_sTDEP_FINAL/T80/outfile.nsamples_study_corrections`.
  Scaling its 0.15 µeV/atom standard error by √(100000/1000) gives about
  1.5 µeV/atom. The 10 µeV/atom tolerance allows for sampling variability.
  A separate check compares the reported offset with the mean residual
  from the same 1,000 configurations to tightly test subtraction and units.
  Sampled temperature derivatives and the resulting totals are excluded.
