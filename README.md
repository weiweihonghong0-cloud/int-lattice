# int-lattice

Pure MoonBit library for **exact arbitrary-precision integer matrix normal
forms (HNF / SNF)**, **linear Diophantine systems**, and **lattice basis
reduction (LLL / BKZ / SVP / CVP)**.

- **Zero external dependencies**: depends only on `moonbitlang/core` (`BigInt`).
- **Bit-identical across all 4 targets**: `wasm`, `wasm-gc`, `js`, and `native`
  with `--deny-warn`.
- **Zero floating-point drift**: Bareiss fraction-free elimination, exact
  `BigRat` Gram-Schmidt, and exact unimodular transformation certificates
  (`|det(U)| == 1`).

## Architecture (strictly acyclic package graph)

```text
types/        LatticeError, BigRat (exact rationals), IntMat (exact BigInt matrices)
  └── arith/        gcd, lcm, ext_gcd, div_rem_floor/euclid, isqrt, Bareiss det/rank/inv_unimodular/solve_rational
        ├── normal/       Row & Column HNF (H = U*A, H = A*V), Smith Normal Form (S = U*A*V), simplicial homology
        │     └── diophantine/  primitive int_kernel, solve_diophantine (Ax = b), lattice_contains/equal, sublattice_index
        └── lll/          exact rational Gram-Schmidt, exact-arithmetic LLL + verifier, integer relation finder
              └── bkz/          Schnorr-Euchner exact SVP/CVP enumeration, Babai nearest-plane CVP, exact BKZ reduction
```

Verification packages (`for "test"` only):

- `integration/` — 3-way Bareiss/HNF/SNF cross-checks, Diophantine vs rational
  solver vs HNF membership, LLL/BKZ/SVP Gram-determinant invariants, rectangular
  CVP vs brute-force grid, and 6-vertex triangulated `RP^2` homology.
- `audit/` — degenerate `0x0`/`1x1`/zero matrices, 128-bit (`> 2^100`) `BigInt`
  overflow-free tests, all error guards, and 7D knapsack BKZ tests.

## Quick Verification

```bash
moon check --target all --deny-warn
moon build --target all
moon test --target all
moon fmt --check
```

Current baseline (`moon 0.1.20260904`, `moonc v0.10.12`): **26 tests** pass on
all 4 targets (`wasm`, `wasm-gc`, `js`, `native`), **4,286 lines** of MoonBit
(**3,012** library + **324** examples + **950** tests), **80.7%** library branch
coverage (`993 / 1,230`).

## Runnable Examples

### 1. Subset-Sum Knapsack Lattice Attack & Noisy Lattice Decoding

```bash
moon run examples/knapsack_crypto
```

Observed output:

```text
1. Subset-sum (knapsack) lattice attack (n=8, S=13609)
   LLL verified = true, swaps = 62
   BKZ-6 tours = 1, insertions = 0, nodes = 34
   exact message match = true
2. 4D noisy lattice decoding (||noise||^2 = 18)
   Babai dist_sq = 18, recovered = true
   Exact CVP dist_sq = 18, nodes = 3, recovered = true
```

### 2. Compiler Affine Loop Dependence & Unimodular Transform

```bash
moon run examples/compiler_diophantine
```

Observed output:

```text
1. Affine loop dependence: 2*i1 + 3*j1 - 4*i2 + j2 = 4
   dependent! particular x0 valid = true, nullity = 3
   parametric sample t=[1,-2,3] valid = true
2. Parity-separated loop: 2*i1 + 4*j1 - 2*i2 - 4*j2 = 1
   infeasible (proven parallelizable) = true
3. Unimodular loop transform verification
   det(U) = 1, U * U^-1 == I = true
```

### 3. Simplicial Integer Homology (`S^2`, Triangulated `RP^2`, Klein Bottle)

```bash
moon run examples/topology_homology
```

Observed output:

```text
S^2 (4V, 6E, 4F): H0=Z, H1=0, H2=Z, chi=2
RP^2 (6V, 15E, 10F): H0=Z, H1=Z/2Z, H2=0, chi=1
Klein bottle (1V, 2E, 1F): H0=Z, H1=Z (+) Z/2Z, H2=0, chi=0
```

### 4. Exact Integer Relation & Minimal Polynomial Recovery

```bash
moon run examples/minimal_poly
```

Observed output:

```text
1. phi = (1+sqrt(5))/2  ->  -x^2 + x + 1 = 0
2. sqrt(2) + sqrt(3)    ->  x^4 - 10x^2 + 1 = 0
3. cos(2*pi/7)          ->  -8x^3 - 4x^2 + 4x + 1 = 0
```

## Non-Goals (Explicit Scope Boundary)

- Not a floating-point / BLAS linear algebra library (use `moonvec` or `sparse-linalg`).
- Not a symbolic CAS or Groebner-basis system (use `moonsym`).
- Not a production constant-time post-quantum lattice cryptography implementation (no side-channel hardening, no lattice sieving / GPU enumeration for `n > 40`).

## References

- Henri Cohen, *A Course in Computational Algebraic Number Theory*, Springer GTM 138, 1993 (Bareiss, HNF Algorithm 2.4.4, SNF Algorithm 2.4.14, Exact LLL Algorithm 2.6.7).
- A. K. Lenstra, H. W. Lenstra Jr., L. Lovasz, *Factoring polynomials with rational coefficients*, Math. Ann. 261, 1982.
- C. P. Schnorr & M. Euchner, *Lattice Basis Reduction: Improved Practical Algorithms and Solving Subset Sum Problems*, Math. Prog. 66, 1994 (BKZ & Schnorr-Euchner enumeration).
- L. Babai, *On Lovasz' lattice reduction and the nearest lattice point problem*, Combinatorica 6, 1986.
- E. H. Bareiss, *Sylvester's Identity and Multistep Integer-Preserving Gaussian Elimination*, Math. Comp. 22, 1968.
- R. Kannan & A. Bachem, *Polynomial Algorithms for Computing the Smith and Hermite Normal Forms of an Integer Matrix*, SIAM J. Comput. 8, 1979.

## License

Apache-2.0. See [LICENSE](LICENSE).
