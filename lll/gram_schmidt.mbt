///|
/// Exact rational Gram-Schmidt orthogonalization of an `m x n` full-row-rank
/// integer basis `B`.
pub struct GsoResult {
  /// Lower-triangular Gram-Schmidt coefficients `mu[i][j] = <b_i, b_j*> / ||b_j*||^2`
  /// (`mu[i][i] = 1`, `mu[i][j] = 0` for `j > i`).
  mu : Array[Array[@types.BigRat]]
  /// Exact squared Euclidean norms `||b_i*||^2 > 0`.
  b_star_sq : Array[@types.BigRat]
  /// Exact orthogonalized basis vectors `b_i*` in `Q^n`.
  b_star : Array[Array[@types.BigRat]]
} derive(Eq, Debug)

///|
fn rat_vec_dot(
  a : Array[@types.BigRat],
  b : Array[@types.BigRat],
) -> @types.BigRat {
  let mut acc = @types.BigRat::zero()
  for i = 0; i < a.length(); i = i + 1 {
    acc = acc + a[i] * b[i]
  }
  acc
}

///|
fn int_rat_dot(a : Array[BigInt], b : Array[@types.BigRat]) -> @types.BigRat {
  let mut acc = @types.BigRat::zero()
  for i = 0; i < a.length(); i = i + 1 {
    if !a[i].is_zero() {
      acc = acc + @types.BigRat::from_bigint(a[i]) * b[i]
    }
  }
  acc
}

///|
/// Compute the exact rational Gram-Schmidt orthogonalization of the rows of `basis`.
///
/// Raises `EmptyInput` if `basis` has 0 rows or 0 columns, or `NotFullRowRank`
/// if any row is a linear combination of preceding rows.
pub fn gram_schmidt_exact(
  basis : @types.IntMat,
) -> GsoResult raise @types.LatticeError {
  let m = basis.rows()
  let n = basis.cols()
  if m == 0 || n == 0 {
    raise @types.EmptyInput("gram_schmidt_exact: empty basis")
  }
  let rows = basis.to_rows()
  let mu : Array[Array[@types.BigRat]] = Array(capacity=m)
  let b_star_sq : Array[@types.BigRat] = Array(capacity=m)
  let b_star : Array[Array[@types.BigRat]] = Array(capacity=m)

  for i = 0; i < m; i = i + 1 {
    let mu_i = Array::make(m, @types.BigRat::zero())
    mu_i[i] = @types.BigRat::one()
    let v : Array[@types.BigRat] = Array(capacity=n)
    for c = 0; c < n; c = c + 1 {
      v.push(@types.BigRat::from_bigint(rows[i][c]))
    }
    for j = 0; j < i; j = j + 1 {
      let num = int_rat_dot(rows[i], b_star[j])
      let coef = num.div(b_star_sq[j])
      mu_i[j] = coef
      if !coef.is_zero() {
        for c = 0; c < n; c = c + 1 {
          v[c] = v[c] - coef * b_star[j][c]
        }
      }
    }
    let nsq = rat_vec_dot(v, v)
    if nsq.is_zero() {
      raise @types.NotFullRowRank(
        "gram_schmidt_exact: row \{i} is linearly dependent on previous rows",
      )
    }
    mu.push(mu_i)
    b_star_sq.push(nsq)
    b_star.push(v)
  }
  { mu, b_star_sq, b_star, }
}
