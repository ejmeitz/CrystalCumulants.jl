# Final source validation

The final combined source passed all **256 focused F1/F2 assertions** (126 F1,
130 F2) on gpu02 with 40 Julia workers and BLAS1. `results.json` records exit
status and the exact kernel hashes. No per-worker thread pinning was used.

The full enabled test entry point was also attempted. The focused suites
passed there, as did six MgO Ewald comparison assertions. A later unchanged
harmonic mesh test raised `MethodError: det(::CrystallographyCore.Lattice)`
through `primitive_volume` and `_build_ibz_mesh`. The preceding Ewald test
also spent over five minutes compiling a StaticArrays concatenation. This is
not a full-suite pass. Raw logs and the Julia diagnostic snapshot remain on
gpu02. The mesh error is separately probed in the original baseline environment.

This optimization commit does not modify the mesh or Ewald code. The benchmark
harness already uses its documented mesh adapter; the saved optimized-kernel
parity checks therefore do not rely on the failing public mesh constructor.

`run.py --focused` runs the focused checks in the isolated final-source
environment. Without the flag it runs the full test entry point. Scripts use
the archived gpu02 directory layout described in the parent README.
