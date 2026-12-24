///|
/// Exact solution set of a linear Diophantine system `A x = b` over `Z^n`.
pub(all) enum DiophantineSolution {
  /// No integer vector `x in Z^n` satisfies `A x = b`.
  Infeasible
  /// Complete integer solution set `{ particular + kernel_basis * t : t in Z^k }`
  /// where `kernel_basis` has shape `n x k` (`k = n - rank(A)`).
  Feasible(Array[BigInt], @types.IntMat)
} derive(Eq, Debug)

///|
/// Compute an exact primitive Z-basis of the integer right-kernel
/// `ker_Z(A) = { x in Z^n : A x = 0 }`, returned as an `n x (n - rank(A))` matrix
/// whose columns span `ker_Z(A)` over `Z`.
pub fn int_kernel(a : @types.IntMat) -> @types.IntMat raise @types.LatticeError {
  let n = a.cols()
  let res = @normal.hnf_col(a)
  res.v.submatrix(0, n, res.rank, n)
}

///|
/// Solve the linear Diophantine system `A x = b` over `Z^n` via Smith Normal Form
/// (`U * A * V = S`).
///
/// Raises `DimensionMismatch` if `b.length() != a.rows()`.
pub fn solve_diophantine(
  a : @types.IntMat,
  b : Array[BigInt],
) -> DiophantineSolution raise @types.LatticeError {
  let m = a.rows()
  let n = a.cols()
  if b.length() != m {
    raise @types.DimensionMismatch(
      "solve_diophantine: b length \{b.length()} != a.rows() \{m}",
    )
  }
  let sres = @normal.snf(a)
  let c = sres.u.mul_vec(b)
  let r = sres.rank
  for i = 0; i < r; i = i + 1 {
    if !(c[i] % sres.invariant_factors[i]).is_zero() {
      return Infeasible
    }
  }
  for i = r; i < m; i = i + 1 {
    if !c[i].is_zero() {
      return Infeasible
    }
  }
  let y = Array::make(n, 0N)
  for i = 0; i < r; i = i + 1 {
    y[i] = c[i] / sres.invariant_factors[i]
  }
  let particular = sres.v.mul_vec(y)
  let kernel_basis = sres.v.submatrix(0, n, r, n)
  Feasible(particular, kernel_basis)
}

///|
/// Evaluate a concrete integer solution `particular + kernel_basis * t` for a
/// given parameter vector `t in Z^k`.
pub fn eval_diophantine_solution(
  particular : Array[BigInt],
  kernel_basis : @types.IntMat,
  params : Array[BigInt],
) -> Array[BigInt] raise @types.LatticeError {
  if kernel_basis.rows() != particular.length() {
    raise @types.DimensionMismatch(
      "eval_diophantine_solution: kernel row count mismatch",
    )
  }
  if params.length() != kernel_basis.cols() {
    raise @types.DimensionMismatch(
      "eval_diophantine_solution: parameter length \{params.length()} != kernel nullity \{kernel_basis.cols()}",
    )
  }
  let shift = kernel_basis.mul_vec(params)
  @types.vec_add(particular, shift)
}

///|
/// Test whether an integer vector `v` belongs to the row-generated lattice
/// `L(basis) = { c^T * basis : c in Z^m }`.
///
/// Returns `(true, c)` with `c^T * basis == v` if `v in L(basis)`, or
/// `(false, [])` otherwise.
pub fn lattice_contains(
  basis_rows : @types.IntMat,
  v : Array[BigInt],
) -> (Bool, Array[BigInt]) raise @types.LatticeError {
  if v.length() != basis_rows.cols() {
    raise @types.DimensionMismatch(
      "lattice_contains: vector length \{v.length()} != ambient dimension \{basis_rows.cols()}",
    )
  }
  match solve_diophantine(basis_rows.transpose(), v) {
    Infeasible => (false, [])
    Feasible(coords, _) => (true, coords)
  }
}

///|
/// Return `true` iff two integer matrices generate the exact same row-lattice
/// `L(b1) == L(b2)` in `Z^n`.
pub fn lattice_equal(
  b1 : @types.IntMat,
  b2 : @types.IntMat,
) -> Bool raise @types.LatticeError {
  if b1.cols() != b2.cols() {
    return false
  }
  let h1 = @normal.hnf_row(b1)
  let h2 = @normal.hnf_row(b2)
  if h1.rank != h2.rank {
    return false
  }
  h1.h.submatrix(0, h1.rank, 0, b1.cols()) ==
  h2.h.submatrix(0, h2.rank, 0, b2.cols())
}

///|
/// Compute the exact finite index `[L(super_basis) : L(sub_basis)]` of a
/// sublattice inside a full-rank-matching superlattice (both represented by
/// rows).
///
/// Raises `InvalidParameter` if `sub_basis` is not contained in `super_basis`
/// or their ranks do not match.
pub fn sublattice_index(
  super_basis : @types.IntMat,
  sub_basis : @types.IntMat,
) -> BigInt raise @types.LatticeError {
  if super_basis.cols() != sub_basis.cols() {
    raise @types.DimensionMismatch(
      "sublattice_index: ambient dimension mismatch",
    )
  }
  let h_sup = @normal.hnf_row(super_basis)
  let h_sub = @normal.hnf_row(sub_basis)
  if h_sup.rank != h_sub.rank {
    raise @types.InvalidParameter(
      "sublattice_index: lattice ranks differ (\{h_sup.rank} vs \{h_sub.rank})",
    )
  }
  let r = h_sup.rank
  if r == 0 {
    return 1N
  }
  let n = super_basis.cols()
  let sup_basis_min = h_sup.h.submatrix(0, r, 0, n)
  let sub_basis_min = h_sub.h.submatrix(0, r, 0, n)
  // Express every row of sub_basis_min in terms of sup_basis_min: C * sup == sub
  let coeff_rows : Array[Array[BigInt]] = Array(capacity=r)
  for i = 0; i < r; i = i + 1 {
    let row_i = sub_basis_min.row(i)
    let (ok, coords) = lattice_contains(sup_basis_min, row_i)
    if !ok {
      raise @types.InvalidParameter(
        "sublattice_index: sub_basis is not contained in super_basis",
      )
    }
    coeff_rows.push(coords)
  }
  let cmat = @types.IntMat::from_rows(coeff_rows)
  @arith.abs_bi(@arith.det(cmat))
}
