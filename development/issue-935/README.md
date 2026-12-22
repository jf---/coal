# coal#935: cylinder support inflate, GJK/EPA sweep

Harness behind the numbers in coal-library/coal#935. Built against Coal devel `dfe836c3`,
and against the same tree with one of the diffs below applied.

| file | what |
|---|---|
| `inflate_sweep.cpp` | Part A: support-function invariant `d·s(d) ≥ d·s(d')`, plus membership against the true shape. Part B: seeded GJK/EPA sweep, every result checked against closed-form oracles that share no code with Coal. |
| `epa_coincident.cpp` | Identical cylinders at the same pose, EPA iterations and depth error (exact depth `min(2r, 2h)`), `epa_max_iterations = 1000`. |
| `analyze.py` | Paired comparison of two Part B outputs, row by row on (case, config). |
| `cylinder-no-inflate.diff` | Removes the 1e-10 inflate from the cylinder support function only. |
| `gjk-duplicate-guard.diff` | Diagnostic only, not a proposal: stop GJK when the new support point is already in the simplex. |
| `relative-criterion-ablation.diff` | Ablation only, not a proposal: the `Relative` `DualityGap`/`Hybrid` check as `diff ≤ tol·rl²` instead of the current form, which reduces to `diff ≤ tol²`. |

## Oracles (Part B)

`h_X(n) = max_{x in X} n·x` in closed form for the true, uninflated shapes.

- Separated, witnesses `p1`, `p2`: `LB = -h_B(-n) - h_A(n) ≤ d* ≤ |p1 - p2| + out_A(p1) + out_B(p2)`.
  `sep_err` is the distance outside `[LB, UB]`; `sep_gap = UB - LB`.
- Penetrating, depth `δ`, normal `n`: `overlap(n) = h_A(n) + h_B(-n) ≥ δ*`.
  `pen_consistency = δ - overlap(n)`; `pen_excess = δ - min_n overlap(n)`, the minimum taken
  over 2000 Fibonacci directions refined by pattern search.
- Sphere or point vs. cylinder: exact signed distance.

A row counts as bad if the result is non-finite, GJK failed, EPA ran and failed, or an oracle
check is off by more than 1e-3 of the pair's size (1000 × the default tolerance).

Expected looseness, identical in every build: with `Absolute` `DualityGap`/`Hybrid` the tolerance
bounds the squared distance, so 1e-6 allows about 1e-3 of distance error. EPA runs out of faces
on coincident cylinders with r ≤ h.

## Run

```sh
cmake -G Ninja -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<coal-install>
cmake --build build
./build/inflate_sweep A            # support invariant
./build/inflate_sweep B > b.csv    # sweep, ~1 min
python -I analyze.py base.csv patched.csv
./build/epa_coincident
```

Seed 935. The random draws use their own uniform sampler on `mt19937_64` (no `std::*_distribution`),
so the cases are the same on every standard library. Numbers in #935: macOS arm64, Apple clang,
Release, double.
