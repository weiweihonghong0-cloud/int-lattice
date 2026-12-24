# AGENTS.md — int-lattice

Pure MoonBit library for exact arbitrary-precision integer matrix normal forms
(HNF / SNF), linear Diophantine systems, and lattice basis reduction
(LLL / BKZ / SVP / CVP).

## 1. Strictly Acyclic Package Graph

- `types/` — `LatticeError`, `BigRat` (exact rationals), `IntMat` (exact `BigInt` matrices). Zero internal deps.
- `arith/` — exact Euclidean arithmetic, extended GCD, Bareiss fraction-free determinant/rank, unimodular inverse, exact rational solver (`-> types`).
- `normal/` — Row/Column Hermite Normal Form, Smith Normal Form with unimodular certificates, simplicial homology (`-> types, arith`).
- `diophantine/` — primitive integer kernel basis, exact linear Diophantine solver `Ax = b`, sublattice membership/index (`-> types, arith, normal`).
- `lll/` — exact rational Gram-Schmidt, exact-arithmetic LLL reduction with unimodular transform and verifier, LLL integer relation finder (`-> types, arith`).
- `bkz/` — Schnorr-Euchner exact SVP/CVP enumeration, Babai nearest-plane CVP, BKZ block reduction (`-> types, arith, lll`).
- `integration/` — cross-method differential verification suite (`for "test"` only).
- `audit/` — adversarial edge-case, huge-BigInt, and panic-freedom tests (`for "test"` only).
- `examples/*/` — runnable domain demos (`pkgtype(kind: "executable")`).

## 2. Guardrails

1. Zero external dependencies (`moonbitlang/core` only).
2. All four targets (`wasm`, `wasm-gc`, `js`, `native`) must pass `moon check --target all --deny-warn`, `moon build --target all`, `moon test --target all`, and `moon fmt --check`.
3. Every `pub` symbol has `///` documentation.
4. No UTF-8 BOM.
5. Every algorithm must emit or satisfy an independently checkable exact algebraic certificate.
