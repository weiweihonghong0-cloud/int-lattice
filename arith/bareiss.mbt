///|
/// Exact determinant of a square `IntMat` via Bareiss fraction-free Gaussian
/// elimination (`O(n^3)` exact `BigInt` operations with zero rational arithmetic).
/// Raises `DimensionMismatch` if `a` is not square.
pub fn det(a : @types.IntMat) -> BigInt raise @types.LatticeError {
  if !a.is_square() {
    raise @types.DimensionMismatch(
      "det: matrix must be square, got \{a.rows()}x\{a.cols()}",
    )
  }
  let n = a.rows()
  if n == 0 {
    return 1N
  }
  if n == 1 {
    return a.get(0, 0)
  }
  let m = a.to_rows()
  let mut sign = 1N
  let mut prev_piv = 1N
  for k = 0; k < n - 1; k = k + 1 {
    // Find a non-zero pivot row p >= k in column k
    let mut piv_row = -1
    for i = k; i < n; i = i + 1 {
      if !m[i][k].is_zero() {
        piv_row = i
        break
      }
    }
    if piv_row == -1 {
      return 0N
    }
    if piv_row != k {
      let tmp = m[k]
      m[k] = m[piv_row]
      m[piv_row] = tmp
      sign = -sign
    }
    let piv = m[k][k]
    for i = k + 1; i < n; i = i + 1 {
      let aik = m[i][k]
      for j = k + 1; j < n; j = j + 1 {
        m[i][j] = (piv * m[i][j] - aik * m[k][j]) / prev_piv
      }
      m[i][k] = 0N
    }
    prev_piv = piv
  }
  sign * m[n - 1][n - 1]
}

///|
/// Exact rank over `Q` of an arbitrary `m x n` `IntMat` via Bareiss
/// fraction-free elimination.
pub fn rank(a : @types.IntMat) -> Int {
  let rows = a.rows()
  let cols = a.cols()
  if rows == 0 || cols == 0 {
    return 0
  }
  let m = a.to_rows()
  let mut r = 0
  let mut prev_piv = 1N
  for c = 0; c < cols && r < rows; c = c + 1 {
    let mut piv_row = -1
    for i = r; i < rows; i = i + 1 {
      if !m[i][c].is_zero() {
        piv_row = i
        break
      }
    }
    if piv_row == -1 {
      continue
    }
    if piv_row != r {
      let tmp = m[r]
      m[r] = m[piv_row]
      m[piv_row] = tmp
    }
    let piv = m[r][c]
    for i = r + 1; i < rows; i = i + 1 {
      let aic = m[i][c]
      for j = c + 1; j < cols; j = j + 1 {
        m[i][j] = (piv * m[i][j] - aic * m[r][j]) / prev_piv
      }
      m[i][c] = 0N
    }
    prev_piv = piv
    r = r + 1
  }
  r
}

///|
/// Return `true` iff `a` is square and unimodular (`|det(a)| == 1`).
pub fn is_unimodular(a : @types.IntMat) -> Bool raise @types.LatticeError {
  if !a.is_square() {
    return false
  }
  abs_bi(det(a)) == 1N
}

///|
/// Internal Bareiss fraction-free Gauss-Jordan on `[A | B]` (`n x (n + rhs_cols)`).
/// Returns `(det_signed, scaled_rhs)` such that `A * (scaled_rhs / det_signed) == B`.
/// Raises `SingularMatrix` if `A` is singular.
fn bareiss_gauss_jordan(
  a : @types.IntMat,
  rhs : Array[Array[BigInt]],
) -> (BigInt, Array[Array[BigInt]]) raise @types.LatticeError {
  let n = a.rows()
  let k_rhs = if n == 0 { 0 } else { rhs[0].length() }
  if n == 0 {
    return (1N, [])
  }
  let mat = a.to_rows()
  let aug : Array[Array[BigInt]] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    aug.push(rhs[i].copy())
  }
  let mut prev_piv = 1N
  for k = 0; k < n; k = k + 1 {
    let mut piv_row = -1
    for i = k; i < n; i = i + 1 {
      if !mat[i][k].is_zero() {
        piv_row = i
        break
      }
    }
    if piv_row == -1 {
      raise @types.SingularMatrix("bareiss_gauss_jordan: matrix is singular")
    }
    if piv_row != k {
      let tm = mat[k]
      mat[k] = mat[piv_row]
      mat[piv_row] = tm
      let tr = aug[k]
      aug[k] = aug[piv_row]
      aug[piv_row] = tr
    }
    let piv = mat[k][k]
    for i = 0; i < n; i = i + 1 {
      if i == k {
        continue
      }
      let aik = mat[i][k]
      for j = k + 1; j < n; j = j + 1 {
        mat[i][j] = (piv * mat[i][j] - aik * mat[k][j]) / prev_piv
      }
      for j = 0; j < k_rhs; j = j + 1 {
        aug[i][j] = (piv * aug[i][j] - aik * aug[k][j]) / prev_piv
      }
      mat[i][k] = 0N
    }
    prev_piv = piv
  }
  // At termination, every diagonal entry equals `prev_piv` (up to exact Bareiss invariant):
  // specifically `prev_piv * X == aug`.
  (prev_piv, aug)
}

///|
/// Exact integer inverse `A^{-1}` of a unimodular matrix (`|det(A)| == 1`).
/// Raises `DimensionMismatch` if `a` is not square, or `SingularMatrix` if `|det(A)| != 1`.
pub fn inv_unimodular(
  a : @types.IntMat,
) -> @types.IntMat raise @types.LatticeError {
  if !a.is_square() {
    raise @types.DimensionMismatch("inv_unimodular: matrix must be square")
  }
  let n = a.rows()
  if n == 0 {
    return @types.IntMat::identity(0)
  }
  let eye = @types.IntMat::identity(n).to_rows()
  let (d, aug) = bareiss_gauss_jordan(a, eye)
  if abs_bi(d) != 1N {
    raise @types.SingularMatrix("inv_unimodular: determinant is \{d}, not +/-1")
  }
  if d == -1N {
    for i = 0; i < n; i = i + 1 {
      for j = 0; j < n; j = j + 1 {
        aug[i][j] = -aug[i][j]
      }
    }
  }
  @types.IntMat::from_rows(aug)
}

///|
/// Solve the exact square linear system `A x = b` over `Q` via Bareiss
/// fraction-free Gauss-Jordan.
/// Raises `DimensionMismatch` on shape mismatch or `SingularMatrix` if `det(A) == 0`.
pub fn solve_rational(
  a : @types.IntMat,
  b : Array[BigInt],
) -> Array[@types.BigRat] raise @types.LatticeError {
  if !a.is_square() {
    raise @types.DimensionMismatch("solve_rational: matrix must be square")
  }
  let n = a.rows()
  if b.length() != n {
    raise @types.DimensionMismatch("solve_rational: rhs length mismatch")
  }
  if n == 0 {
    return []
  }
  let rhs : Array[Array[BigInt]] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    rhs.push([b[i]])
  }
  let (d, aug) = bareiss_gauss_jordan(a, rhs)
  let out : Array[@types.BigRat] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    out.push(@types.BigRat::new(aug[i][0], d))
  }
  out
}
