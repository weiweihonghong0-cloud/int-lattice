///|
/// Result of Row Hermite Normal Form: `h == u * a` with unimodular `u`
/// (`|det(u)| == 1`).
pub struct HnfRowResult {
  /// Canonical upper-echelon Row Hermite Normal Form (`m x n`).
  h : @types.IntMat
  /// Unimodular left multiplier (`m x m`) satisfying `u * a == h`.
  u : @types.IntMat
  /// Column indices of the `rank` pivots (`0 <= pivots[0] < ... < pivots[r-1]`).
  pivots : Array[Int]
  /// Exact rank of the matrix (`pivots.length()`).
  rank : Int
} derive(Eq, Debug)

///|
/// Result of Column Hermite Normal Form: `h == a * v` with unimodular `v`
/// (`|det(v)| == 1`).
pub struct HnfColResult {
  /// Canonical lower-echelon Column Hermite Normal Form (`m x n`).
  h : @types.IntMat
  /// Unimodular right multiplier (`n x n`) satisfying `a * v == h`.
  v : @types.IntMat
  /// Row indices of the `rank` pivots (`0 <= pivots[0] < ... < pivots[r-1]`).
  pivots : Array[Int]
  /// Exact rank of the matrix (`pivots.length()`).
  rank : Int
} derive(Eq, Debug)

///|
/// Compute the canonical Row Hermite Normal Form of an arbitrary `m x n` integer
/// matrix `a`, returning `HnfRowResult` with `h == u * a` and `|det(u)| == 1`.
///
/// Uses smallest-pivot Euclidean reduction with nearest-integer quotient steps
/// to curb intermediate coefficient swell.
pub fn hnf_row(a : @types.IntMat) -> HnfRowResult raise @types.LatticeError {
  let m = a.rows()
  let n = a.cols()
  let h = a.clone()
  let u = @types.IntMat::identity(m)
  let pivots : Array[Int] = []
  let mut r = 0
  for c = 0; c < n && r < m; c = c + 1 {
    // Reduce column c in rows r..m-1 until at most one non-zero entry remains
    while true {
      let mut best_row = -1
      let mut best_abs = 0N
      let mut nonzero_count = 0
      for i = r; i < m; i = i + 1 {
        let v = @arith.abs_bi(h.get(i, c))
        if !v.is_zero() {
          nonzero_count = nonzero_count + 1
          if best_row == -1 || v < best_abs {
            best_row = i
            best_abs = v
          }
        }
      }
      if nonzero_count == 0 {
        break
      }
      if best_row != r {
        h.swap_rows(r, best_row)
        u.swap_rows(r, best_row)
      }
      if h.get(r, c) < 0N {
        h.neg_row(r)
        u.neg_row(r)
      }
      if nonzero_count == 1 {
        break
      }
      let piv = h.get(r, c)
      for i = r + 1; i < m; i = i + 1 {
        let val = h.get(i, c)
        if !val.is_zero() {
          let q = @arith.round_div_nearest(val, piv)
          let q_eff = if q.is_zero() {
            if val > 0N {
              1N
            } else {
              -1N
            }
          } else {
            q
          }
          h.add_mul_row(i, r, -q_eff)
          u.add_mul_row(i, r, -q_eff)
        }
      }
    }
    if h.get(r, c).is_zero() {
      continue
    }
    // Canonicalize pivot sign and reduce all entries strictly above (r, c)
    if h.get(r, c) < 0N {
      h.neg_row(r)
      u.neg_row(r)
    }
    let piv = h.get(r, c)
    for k = 0; k < r; k = k + 1 {
      let val = h.get(k, c)
      if !val.is_zero() {
        let (q, _) = @arith.div_rem_floor(val, piv)
        if !q.is_zero() {
          h.add_mul_row(k, r, -q)
          u.add_mul_row(k, r, -q)
        }
      }
    }
    pivots.push(c)
    r = r + 1
  }
  { h, u, pivots, rank: r, }
}

///|
/// Compute the canonical Column Hermite Normal Form of an arbitrary `m x n`
/// integer matrix `a`, returning `HnfColResult` with `h == a * v` and
/// `|det(v)| == 1`.
pub fn hnf_col(a : @types.IntMat) -> HnfColResult raise @types.LatticeError {
  let row_res = hnf_row(a.transpose())
  {
    h: row_res.h.transpose(),
    v: row_res.u.transpose(),
    pivots: row_res.pivots,
    rank: row_res.rank,
  }
}

///|
/// Independently verify all algebraic certificates of a Row HNF result:
/// 1. `res.u * a == res.h`
/// 2. `|det(res.u)| == 1` (unimodular)
/// 3. Strictly increasing pivot columns, positive pivots, zero entries below/left
///    of pivots, and `0 <= h[k, p_i] < h[i, p_i]` strictly above each pivot.
pub fn verify_hnf_row(
  a : @types.IntMat,
  res : HnfRowResult,
) -> Bool raise @types.LatticeError {
  if res.h.rows() != a.rows() || res.h.cols() != a.cols() {
    return false
  }
  if res.u.rows() != a.rows() || res.u.cols() != a.rows() {
    return false
  }
  if res.rank != res.pivots.length() {
    return false
  }
  if !@arith.is_unimodular(res.u) {
    return false
  }
  if res.u.mul(a) != res.h {
    return false
  }
  let m = res.h.rows()
  let n = res.h.cols()
  let mut prev_p = -1
  for i = 0; i < res.rank; i = i + 1 {
    let p = res.pivots[i]
    if p <= prev_p || p >= n {
      return false
    }
    prev_p = p
    // Leading zeros before pivot
    for j = 0; j < p; j = j + 1 {
      if !res.h.get(i, j).is_zero() {
        return false
      }
    }
    let piv = res.h.get(i, p)
    if piv <= 0N {
      return false
    }
    // Entries above pivot must lie in [0, piv)
    for k = 0; k < i; k = k + 1 {
      let v = res.h.get(k, p)
      if v < 0N || v >= piv {
        return false
      }
    }
  }
  // Trailing rows must be identically zero
  for i = res.rank; i < m; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      if !res.h.get(i, j).is_zero() {
        return false
      }
    }
  }
  true
}

///|
/// Independently verify all algebraic certificates of a Column HNF result:
/// `a * res.v == res.h`, `|det(res.v)| == 1`, and canonical column-echelon bounds.
pub fn verify_hnf_col(
  a : @types.IntMat,
  res : HnfColResult,
) -> Bool raise @types.LatticeError {
  let as_row : HnfRowResult = {
    h: res.h.transpose(),
    u: res.v.transpose(),
    pivots: res.pivots,
    rank: res.rank,
  }
  verify_hnf_row(a.transpose(), as_row)
}
