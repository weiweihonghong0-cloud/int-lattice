///|
/// Configuration parameters for exact-arithmetic LLL lattice reduction.
pub struct LllOptions {
  /// Lovasz parameter `delta` strictly in `(1/4, 1)` (default `3/4`).
  delta : @types.BigRat
  /// Maximum number of adjacent basis swaps allowed before raising `BudgetExceeded`.
  max_swaps : Int
} derive(Eq, Debug)

///|
/// Default LLL options: `delta = 3/4`, `max_swaps = 100_000`.
pub fn LllOptions::default() -> LllOptions raise @types.LatticeError {
  { delta: @types.BigRat::from_ints(3, 4), max_swaps: 100000, }
}

///|
/// High-quality LLL options: `delta = 99/100`, `max_swaps = 200_000`.
pub fn LllOptions::strict() -> LllOptions raise @types.LatticeError {
  { delta: @types.BigRat::from_ints(99, 100), max_swaps: 200000, }
}

///|
/// Construct validated custom LLL options (`1/4 < delta < 1`, `max_swaps > 0`).
pub fn LllOptions::new(
  delta : @types.BigRat,
  max_swaps? : Int = 100000,
) -> LllOptions raise @types.LatticeError {
  let quarter = @types.BigRat::from_ints(1, 4)
  let one = @types.BigRat::one()
  if delta <= quarter || delta >= one {
    raise @types.InvalidParameter(
      "LllOptions::new: delta must satisfy 1/4 < delta < 1, got \{delta}",
    )
  }
  if max_swaps <= 0 {
    raise @types.InvalidParameter("LllOptions::new: max_swaps must be positive")
  }
  { delta, max_swaps, }
}

///|
/// Result of exact-arithmetic LLL reduction:
/// `basis == transform * input` with `|det(transform)| == 1`.
pub struct LllResult {
  /// LLL-reduced row basis (`m x n`).
  basis : @types.IntMat
  /// Unimodular transformation (`m x m`) satisfying `transform * input == basis`.
  transform : @types.IntMat
  /// Number of Lovasz swaps performed.
  swaps : Int
  /// Lovasz parameter `delta` used for reduction.
  delta : @types.BigRat
} derive(Eq, Debug)

///|
fn size_reduce_step(
  b : @types.IntMat,
  u : @types.IntMat,
  mu : Array[Array[@types.BigRat]],
  k : Int,
  j : Int,
) -> Unit raise @types.LatticeError {
  let q = mu[k][j].round_nearest()
  if q.is_zero() {
    return
  }
  b.add_mul_row(k, j, -q)
  u.add_mul_row(k, j, -q)
  let q_rat = @types.BigRat::from_bigint(q)
  for l = 0; l <= j; l = l + 1 {
    mu[k][l] = mu[k][l] - q_rat * mu[j][l]
  }
}

///|
fn gso_swap_update(
  mu : Array[Array[@types.BigRat]],
  b_star_sq : Array[@types.BigRat],
  k : Int,
  m : Int,
) -> Unit raise @types.LatticeError {
  let mu_val = mu[k][k - 1]
  let b_prev = b_star_sq[k - 1]
  let b_curr = b_star_sq[k]
  let new_b_prev = b_curr + mu_val * mu_val * b_prev
  let new_mu = mu_val * b_prev.div(new_b_prev)
  let new_b_curr = b_curr * b_prev.div(new_b_prev)

  b_star_sq[k - 1] = new_b_prev
  b_star_sq[k] = new_b_curr
  mu[k][k - 1] = new_mu

  for j = 0; j < k - 1; j = j + 1 {
    let tmp = mu[k - 1][j]
    mu[k - 1][j] = mu[k][j]
    mu[k][j] = tmp
  }
  for i = k + 1; i < m; i = i + 1 {
    let t = mu[i][k]
    mu[i][k] = mu[i][k - 1] - mu_val * t
    mu[i][k - 1] = t + new_mu * mu[i][k]
  }
}

///|
/// Run exact-arithmetic LLL lattice basis reduction on a full-row-rank `m x n`
/// integer row-basis matrix `basis`.
///
/// Uses exact `BigRat` Gram-Schmidt incremental updates so there is zero
/// floating-point drift on ill-conditioned or large-entry lattices, and returns
/// the exact unimodular certificate `transform` (`transform * basis == result.basis`).
pub fn lll_reduce(
  basis : @types.IntMat,
  options? : LllOptions,
) -> LllResult raise @types.LatticeError {
  let opts = match options {
    Some(o) => o
    None => LllOptions::default()
  }
  let quarter = @types.BigRat::from_ints(1, 4)
  let one = @types.BigRat::one()
  if opts.delta <= quarter || opts.delta >= one {
    raise @types.InvalidParameter("lll_reduce: delta must lie in (1/4, 1)")
  }
  if opts.max_swaps <= 0 {
    raise @types.InvalidParameter("lll_reduce: max_swaps must be positive")
  }
  let m = basis.rows()
  let n = basis.cols()
  if m == 0 || n == 0 {
    raise @types.EmptyInput("lll_reduce: empty basis")
  }
  if m > n {
    raise @types.NotFullRowRank(
      "lll_reduce: row count \{m} exceeds ambient dimension \{n}",
    )
  }
  let b = basis.clone()
  let u = @types.IntMat::identity(m)
  let gso = gram_schmidt_exact(b)
  let mu = gso.mu
  let b_star_sq = gso.b_star_sq

  let mut k = 1
  let mut swaps = 0
  while k < m {
    size_reduce_step(b, u, mu, k, k - 1)
    let lhs = b_star_sq[k]
    let rhs = (opts.delta - mu[k][k - 1] * mu[k][k - 1]) * b_star_sq[k - 1]
    if lhs >= rhs {
      let mut j = k - 2
      while j >= 0 {
        size_reduce_step(b, u, mu, k, j)
        j = j - 1
      }
      k = k + 1
    } else {
      if swaps >= opts.max_swaps {
        raise @types.BudgetExceeded(
          "lll_reduce: exceeded max_swaps (\{opts.max_swaps})",
        )
      }
      b.swap_rows(k - 1, k)
      u.swap_rows(k - 1, k)
      gso_swap_update(mu, b_star_sq, k, m)
      swaps = swaps + 1
      k = if k > 1 { k - 1 } else { 1 }
    }
  }
  { basis: b, transform: u, swaps, delta: opts.delta, }
}

///|
/// Independently verify all 4 exact LLL certificates from scratch:
/// 1. `res.transform * input == res.basis`
/// 2. `|det(res.transform)| == 1` (unimodular basis equivalence)
/// 3. Size reduction: `|mu[i][j]| <= 1/2` for all `0 <= j < i < m`
/// 4. Lovasz condition: `||b_k*||^2 >= (delta - mu[k][k-1]^2) * ||b_{k-1}*||^2`
pub fn verify_lll(
  input : @types.IntMat,
  res : LllResult,
) -> Bool raise @types.LatticeError {
  if res.basis.rows() != input.rows() || res.basis.cols() != input.cols() {
    return false
  }
  if !@arith.is_unimodular(res.transform) {
    return false
  }
  if res.transform.mul(input) != res.basis {
    return false
  }
  let gso = gram_schmidt_exact(res.basis)
  let m = res.basis.rows()
  let half = @types.BigRat::from_ints(1, 2)
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < i; j = j + 1 {
      if gso.mu[i][j].abs() > half {
        return false
      }
    }
  }
  for k = 1; k < m; k = k + 1 {
    let lhs = gso.b_star_sq[k]
    let rhs = (res.delta - gso.mu[k][k - 1] * gso.mu[k][k - 1]) *
      gso.b_star_sq[k - 1]
    if lhs < rhs {
      return false
    }
  }
  true
}

///|
/// Find a short non-zero integer linear relation `c = [c_0, ..., c_{n-1}]`
/// such that `sum_i c_i * scaled_values[i] ≈ 0` using LLL (`delta = 99/100`)
/// on the augmented lattice `[I_n | weight * scaled_values]`.
///
/// Note on scaling: when `scaled_values` are already quantized to `P` digits
/// (rounding error `O(1)` in the least significant digit), use `weight = 1N`
/// so the rounding residual stays comparable to `||c||` rather than being
/// amplified above spurious exact-zero relations. Use larger `weight` when
/// `scaled_values` are exact integers (e.g. searching for exact linear
/// dependencies).
///
/// The returned relation vector is primitive (`vec_gcd == 1`) with its first
/// non-zero entry normalized to be positive.
pub fn find_integer_relation(
  scaled_values : Array[BigInt],
  weight : BigInt,
) -> Array[BigInt] raise @types.LatticeError {
  let n = scaled_values.length()
  if n == 0 {
    raise @types.EmptyInput("find_integer_relation: empty input")
  }
  if weight <= 0N {
    raise @types.InvalidParameter(
      "find_integer_relation: weight must be strictly positive",
    )
  }
  let rows : Array[Array[BigInt]] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    let r = Array::make(n + 1, 0N)
    r[i] = 1N
    r[n] = weight * scaled_values[i]
    rows.push(r)
  }
  let mat = @types.IntMat::from_rows(rows)
  let res = lll_reduce(mat, options=LllOptions::strict())
  // Pick the shortest basis row in the reduced lattice
  let mut best_idx = 0
  let mut best_norm = @types.vec_norm_sq(res.basis.row(0))
  for i = 1; i < n; i = i + 1 {
    let nsq = @types.vec_norm_sq(res.basis.row(i))
    if nsq < best_norm {
      best_norm = nsq
      best_idx = i
    }
  }
  let best_row = res.basis.row(best_idx)
  let coeff = Array::make(n, 0N)
  for i = 0; i < n; i = i + 1 {
    coeff[i] = best_row[i]
  }
  let prim = @arith.primitive_part(coeff)
  // Normalize sign so first non-zero coefficient is positive
  for x in prim {
    if !x.is_zero() {
      if x < 0N {
        for j = 0; j < n; j = j + 1 {
          prim[j] = -prim[j]
        }
      }
      break
    }
  }
  prim
}
