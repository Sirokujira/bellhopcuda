---
paths:
  - "test/**"
  - "*.sh"
  - "compare_*.py"
  - "gen_tests.py"
---

# Testing rules

- Test scripts are POSIX shell. On Windows run them through WSL:
  `wsl -d Ubuntu -- bash -lc "./run_tests.sh ray2D gen_ray2D_pass"`.
- Suite naming is `(ray|tl|eigen|arr)(2D|3D|Nx2D)`; pass/fail lists live in
  `*_pass.txt` / `*_fail.txt` at the repo root.
- `./test_roundtrip.sh`, `./test_errors.sh`, `test/extsetup.cpp` and
  `test/accuracy.cpp` need no BELLHOP (Fortran) build and run in CI. Add a case to
  `accuracy.cpp` (exact solutions, symmetries) when fixing numerical bugs, and to the
  others when fixing input, output, or API bugs.
- To compare to the Fortran version, build with `-DBHC_MATCH_FORTRAN=ON`. By default,
  some results differ on purpose, see "Coverage Tests" in `doc/accuracy.md`. Put new
  intentional differences behind `#ifdef BHC_MATCH_FORTRAN` and list them there.
- Output files (`.ray`, `.shd`, `.arr`, `.prt`) are BELLHOP-compatible binary /
  Fortran-unformatted formats. Never hand-edit them; diff with the `compare_*.py`
  utilities.
- Numerical results depend on float mode: `BHC_USE_FLOATS=ON` (and CUDA
  fast-math) changes outputs. Always compare like configuration against like.
- Never commit generated outputs (`sample.*`, `test/dbg/`, `*.prt`); they are
  gitignored.
