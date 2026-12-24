# Development Log — int-lattice

Real implementation findings and fixes caught during initial build and testing.

## 1. BKZ unimodular completion rotation order (real bug caught and fixed)

- **Symptom**: During review of `complete_primitive_row_unimodular(p)` in
  `bkz/bkz.mbt`, hand-tracing a non-adjacent primitive vector `p = [2, 0, 3]`
  showed that right-multiplying `W` by `(E_k^{-1})^T` from `i = d - 1` down to
  `1` produced row `0` equal to `[2, 3, 0]` instead of `[2, 0, 3]`, even though
  `|det(W)| == 1` still held.
- **Root cause**: Reducing `p^T` from bottom to top yields
  `E_1 * E_2 * ... * E_{d-1} * p^T = e_0`, so
  `p = e_0^T * (E_1^{-1})^T * ... * (E_{d-1}^{-1})^T`. Because the loop runs
  from `d - 1` down to `1`, each new factor `(E_k^{-1})^T` must be applied on
  the **left** (combining rows `i - 1` and `i` of `W`), not the right.
- **Fix & regression test**: Switched `complete_primitive_row_unimodular` to
  left-multiply rows `(i - 1, i)` of `W` and added `bkz/bkz_wbtest.mbt`
  checking `w.row(0) == p` and `is_unimodular(w)` across `[2, 0, 3]`,
  `[0, 0, 1]`, `[-1, 0, 0]`, `[6, 10, 15]`, `[-3, 0, 5, 0, -7]`, and
  `[0, -4, 6, 9]`.

## 2. Quantization-noise amplification in LLL integer relation detection

- **Symptom**: On 15-digit scaled powers of `sqrt(2) + sqrt(3)`, passing
  `weight = 1_000_000N` into `find_integer_relation` returned a spurious
  `[2503, -5684, -4736, -8393, 3303]` instead of `[1, 0, -10, 0, 1]`.
- **Root cause**: The true relation had a least-significant-digit rounding
  residual of `2` (out of `10^15`). Multiplying by an extra `weight = 10^6`
  inflated that rounding residual to `2,000,000`, making the true relation
  longer in Euclidean norm than a spurious exact-zero vector of norm `~10^4`.
- **Fix**: Documented exact weight selection in `find_integer_relation`
  (`weight = 1N` when inputs are already quantized to `P` digits; larger
  `weight` only for exact integer inputs) and verified exact recovery of
  `phi`, `sqrt(2) + sqrt(3)`, and `cos(2*pi/7)`.

## 3. Unintentional short vector in 4D CVP example basis

- **Symptom**: In the first draft of `examples/knapsack_crypto`, both Babai and
  exact CVP returned `dist_sq = 2` on a noise vector with `||noise||^2 = 18`
  and reported `recovered = false`.
- **Root cause**: Not a solver bug — the hand-picked 4D matrix happened to
  contain the short lattice vector `[1, -1, 1, -1] * B = [3, -1, 2, -2]`
  (`||v||^2 = 18`), which differed from `noise = [2, -1, 3, -2]` by only
  `[-1, 0, 1, 0]` (`||diff||^2 = 2`). Both solvers were mathematically right to
  return the closer lattice point.
- **Fix**: Updated the example basis to a well-conditioned 4D lattice whose
  Voronoi radius strictly contains `||noise|| = sqrt(18)`.
