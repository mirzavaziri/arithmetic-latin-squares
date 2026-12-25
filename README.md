# Arithmetic Latin squares

Code and data for the paper **"Latin squares whose rows are arithmetic progressions"**
by Madjid Mirzavaziri and Daniel Yaqubi.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25623191.svg)](https://doi.org/10.5281/zenodo.25623191)

An *arithmetic Latin square* of order n is a Latin square whose rows are arithmetic
progressions modulo n: row c is `c, c+a(c), c+2a(c), ...` with a(c) a unit mod n.
R(n) is the number of reduced ones. The sequence begins
`1, 1, 1, 2, 1, 2, 1, 16, 9, 4, 1, 100, 1, 6, 31, 2048, ...`

## Contents

`python/`
- `rvalues.py` — prints R(n) for all n up to a bound (`python3 rvalues.py 419`).
- `A3.py` — layered recursion (Theorem 4.1) combined with the rod formula and the one-deep-prime system.
- `f0.py`, `f.py` — factorisation, rod-configuration count (Section 5), helpers.
- `gf.py` — closed recursive system for one deep prime (Theorem 6.1).
- `dp.py` — independent direct recursion over the digit tree, used to check `gf.py`.
- `kform.py`, `kpin.py` — random tests of the class-count formulas.

`cpp/` (compile with `g++ -O2 -std=c++17`)
- `br.cpp` — exhaustive count for small states (ground truth).
- `rod.cpp`, `deep2.cpp` — enumeration over rod configurations; checks of Sections 5–6.
- `eng.cpp` (+ `eng_lib.h`, `rod_lib.h`) — the computation for n = 360 (Section 7):
  `./eng 2 3 5 4 | python3 crt.py` prints the non-layered part of the half count.
- `check.cpp`, `gen.cpp`, `genc.cpp` — random checks of Proposition 7.1 against direct counts.
- `crt.py` — Chinese remaindering of the four modular results.

`data/`
- `R_values_1_419.txt` — R(n) for 1 ≤ n ≤ 419 (b-file format).
- `out360.txt` — raw output of `eng` for n = 360.

## License
MIT (see LICENSE).
