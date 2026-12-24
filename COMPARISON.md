# Ecosystem Comparison and Duplicate Check (2026-12-24)

Before creating `int-lattice`, the live `mooncakes.io/api/v0/modules` registry
index (**4,734 unique modules**) was queried on **2026-12-24**.

## Search terms scanned

Case-insensitive regex scan across `name`, `description`, and `keywords`:

`(\blll\b | \bbkz\b | hermite.?normal | smith.?normal | \bhnf\b | \bsnf\b | diophantine | lattice.?reduc | unimodular | shortest.?vector | 格约简 | 格基 | 史密斯标准 | 埃尔米特标准 | 丢番图 | 整数矩阵)`

## Results

**0 / 4,734 matches** across the entire live `mooncakes.io` registry.

Zero existing modules on `mooncakes.io` implement:

- fraction-free Bareiss exact integer determinant, rank, and unimodular inverse over `BigInt`,
- canonical Row and Column Hermite Normal Form (`H = U * A`, `H = A * V`) with unimodular certificates,
- canonical Smith Normal Form (`S = U * A * V`) with bilateral unimodular certificates and simplicial integer homology (Betti numbers + torsion invariant factors),
- exact linear Diophantine system solving (`A x = b` over `Z^n`) and primitive integer kernel basis extraction,
- exact rational-arithmetic LLL lattice basis reduction with unimodular transform and integer relation detection, or
- BKZ block reduction, Babai nearest-plane CVP, and exact Schnorr-Euchner SVP/CVP tree enumeration.

## Adjacent libraries (complementary, non-overlapping)

| Module | Domain | Relationship to `int-lattice` |
|---|---|---|
| `moonbitstack/moonvec@0.2.5` | Floating-point / typed N-D arrays and dense linear algebra (LU, QR, SVD, Schur) | Complementary: IEEE 754 floating-point arrays vs exact `BigInt`/`BigRat` integer normal forms and lattice reduction. |
| `moonbitstack/moonsym@0.1.5` | Symbolic computer algebra (DAG, e-graphs, Groebner bases, symbolic calculus/ODE) | Complementary: symbolic polynomial/expression manipulation vs exact integer matrix normal forms (`HNF`/`SNF`), Diophantine systems, and Euclidean lattice reduction (`LLL`/`BKZ`/`SVP`/`CVP`). |
| `lhw153766-ctrl/sparse-linalg@0.4.0` | Sparse floating-point linear algebra (CSR/CSC, LU/LDLT, Krylov, Lanczos/Arnoldi) | Complementary: sparse floating-point numerical solvers vs dense exact `BigInt` integer algebra and lattice geometry. |
| `lhw153766-ctrl/cheb-approx@0.3.1` | Chebyshev spectral approximation, adaptive quadrature, AAA, 1D BVP | Complementary: continuous real-function approximation vs discrete integer lattices. |
| `moonbitstack/moonopt@0.2.2` | Continuous/MIP mathematical optimization (simplex, IPM, ADMM, SDP, CP-SAT) | Complementary: numerical optimization solvers vs exact algebraic certificates (`HNF`/`SNF`/`LLL`/`BKZ`). |

## Independent verification strategy

Every core algorithm in `int-lattice` is verified in
`integration/differential_test.mbt` and `audit/adversarial_test.mbt` by
independent algebraic certificates and cross-method checks:

1. **3-way determinant and rank agreement**: `|Bareiss det(A)| == prod(HNF_row pivots) == prod(HNF_col pivots) == prod(SNF invariant factors)` and 4-way rank equality.
2. **Unimodular roundtrip inversion**: `inv_unimodular(U) * H == A` and `inv_unimodular(U) * S * inv_unimodular(V) == A`.
3. **Diophantine vs rational solver vs HNF membership**: exact square `solve_diophantine` agrees with integrality of Bareiss `solve_rational`, and general feasibility agrees with `lattice_contains(A^T, b)`.
4. **Lattice and Gram determinant invariance**: `lattice_equal(B, LLL(B))`, `lattice_equal(B, BKZ(B))`, and `det(B B^T) == det(LLL LLL^T) == det(BKZ BKZ^T)`.
5. **Exact enumeration vs exhaustive brute-force**: `svp_exact` and `cvp_exact` match exhaustive integer box search on 2D/3D/4D square and rectangular lattices, and satisfy `dist_sq(exact) <= dist_sq(babai)`.
6. **Topological ground truth**: full 6-vertex, 15-edge, 10-triangle triangulation of `RP^2` (hemi-icosahedron) verified to produce `H_0 = Z`, `H_1 = Z/2Z`, `H_2 = 0`.
