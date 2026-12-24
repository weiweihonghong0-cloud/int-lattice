///|
/// Result of Smith Normal Form: `s == u * a * v` with unimodular `u`, `v`
/// (`|det(u)| == 1`, `|det(v)| == 1`) and diagonal invariant factors
/// `d_0 | d_1 | ... | d_{rank-1}` (`d_i > 0`).
pub struct SnfResult {
  /// Diagonal Smith Normal Form (`m x n`).
  s : @types.IntMat
  /// Unimodular left multiplier (`m x m`).
  u : @types.IntMat
  /// Unimodular right multiplier (`n x n`).
  v : @types.IntMat
  /// Positive diagonal invariant factors satisfying `d_i | d_{i+1}`.
  invariant_factors : Array[BigInt]
  /// Exact rank (`invariant_factors.length()`).
  rank : Int
} derive(Eq, Debug)

///|
/// Exact integer homology group `H_k(X; Z) ~= Z^betti (+) bigoplus Z / t_i Z`.
pub struct HomologyGroup {
  /// Free rank (k-th Betti number).
  betti : Int
  /// Torsion invariant factors (`t_i > 1`, with `t_i | t_{i+1}`).
  torsion : Array[BigInt]
} derive(Eq, Debug)

///|
/// Human-readable display for an integer homology group (e.g. `"Z^1 + Z/2Z"` or `"0"`).
pub impl Show for HomologyGroup with fn output(
  self : HomologyGroup,
  logger : &Logger,
) -> Unit {
  if self.betti == 0 && self.torsion.length() == 0 {
    logger.write_string("0")
    return
  }
  let mut first = true
  if self.betti > 0 {
    if self.betti == 1 {
      logger.write_string("Z")
    } else {
      logger.write_string("Z^\{self.betti}")
    }
    first = false
  }
  for t in self.torsion {
    if !first {
      logger.write_string(" (+) ")
    }
    logger.write_string("Z/\{t}Z")
    first = false
  }
}

///|
/// Compute the canonical Smith Normal Form of an arbitrary `m x n` integer
/// matrix `a`, returning `SnfResult` satisfying `u * a * v == s` with
/// unimodular `u` and `v`.
pub fn snf(a : @types.IntMat) -> SnfResult raise @types.LatticeError {
  let m = a.rows()
  let n = a.cols()
  let s = a.clone()
  let u = @types.IntMat::identity(m)
  let v = @types.IntMat::identity(n)
  let invariant_factors : Array[BigInt] = []
  let limit = if m < n { m } else { n }
  for k = 0; k < limit; k = k + 1 {
    // Pick smallest non-zero absolute entry in S[k..m-1, k..n-1]
    let mut pr = -1
    let mut pc = -1
    let mut best = 0N
    for i = k; i < m; i = i + 1 {
      for j = k; j < n; j = j + 1 {
        let val = @arith.abs_bi(s.get(i, j))
        if !val.is_zero() && (pr == -1 || val < best) {
          pr = i
          pc = j
          best = val
        }
      }
    }
    if pr == -1 {
      break
    }
    if pr != k {
      s.swap_rows(k, pr)
      u.swap_rows(k, pr)
    }
    if pc != k {
      s.swap_cols(k, pc)
      v.swap_cols(k, pc)
    }
    if s.get(k, k) < 0N {
      s.neg_row(k)
      u.neg_row(k)
    }

    // Iterate elimination + divisibility until pivot (k, k) isolates and divides
    // the entire trailing submatrix. Each restart strictly shrinks s[k, k] >= 1.
    while true {
      let mut reduced_pivot = false

      // 1. Clear column k below row k
      for i = k + 1; i < m; i = i + 1 {
        let val = s.get(i, k)
        if !val.is_zero() {
          let piv = s.get(k, k)
          let (q, _) = @arith.div_rem_floor(val, piv)
          if !q.is_zero() {
            s.add_mul_row(i, k, -q)
            u.add_mul_row(i, k, -q)
          }
          if !s.get(i, k).is_zero() {
            // Remainder satisfies 0 < s[i, k] < s[k, k]: swap to shrink pivot
            s.swap_rows(k, i)
            u.swap_rows(k, i)
            if s.get(k, k) < 0N {
              s.neg_row(k)
              u.neg_row(k)
            }
            reduced_pivot = true
            break
          }
        }
      }
      if reduced_pivot {
        continue
      }

      // 2. Clear row k to the right of column k
      for j = k + 1; j < n; j = j + 1 {
        let val = s.get(k, j)
        if !val.is_zero() {
          let piv = s.get(k, k)
          let (q, _) = @arith.div_rem_floor(val, piv)
          if !q.is_zero() {
            s.add_mul_col(j, k, -q)
            v.add_mul_col(j, k, -q)
          }
          if !s.get(k, j).is_zero() {
            // Remainder satisfies 0 < s[k, j] < s[k, k]: swap to shrink pivot
            s.swap_cols(k, j)
            v.swap_cols(k, j)
            if s.get(k, k) < 0N {
              s.neg_row(k)
              u.neg_row(k)
            }
            reduced_pivot = true
            break
          }
        }
      }
      if reduced_pivot {
        continue
      }

      // 3. Verify divisibility of trailing submatrix S[k+1..m-1, k+1..n-1]
      let piv = s.get(k, k)
      let mut bad_row = -1
      for i = k + 1; i < m; i = i + 1 {
        for j = k + 1; j < n; j = j + 1 {
          let entry = s.get(i, j)
          if !(entry % piv).is_zero() {
            bad_row = i
            break
          }
        }
        if bad_row != -1 {
          break
        }
      }
      if bad_row != -1 {
        // Adding bad_row to row k preserves s[k, k] and injects a non-multiple
        // into row k, which guarantees strict shrinkage on the next column pass.
        s.add_mul_row(k, bad_row, 1N)
        u.add_mul_row(k, bad_row, 1N)
        continue
      }
      break
    }

    if s.get(k, k) < 0N {
      s.neg_row(k)
      u.neg_row(k)
    }
    invariant_factors.push(s.get(k, k))
  }
  { s, u, v, invariant_factors, rank: invariant_factors.length(), }
}

///|
/// Independently verify all algebraic certificates of a Smith Normal Form result:
/// 1. `u * a * v == s`
/// 2. `|det(u)| == 1` and `|det(v)| == 1`
/// 3. `s` is strictly diagonal with positive invariant factors `d_0 | d_1 | ...`
pub fn verify_snf(
  a : @types.IntMat,
  res : SnfResult,
) -> Bool raise @types.LatticeError {
  let m = a.rows()
  let n = a.cols()
  if res.s.rows() != m || res.s.cols() != n {
    return false
  }
  if res.u.rows() != m || res.u.cols() != m {
    return false
  }
  if res.v.rows() != n || res.v.cols() != n {
    return false
  }
  if res.rank != res.invariant_factors.length() {
    return false
  }
  if !@arith.is_unimodular(res.u) || !@arith.is_unimodular(res.v) {
    return false
  }
  if res.u.mul(a).mul(res.v) != res.s {
    return false
  }
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let val = res.s.get(i, j)
      if i == j && i < res.rank {
        if val <= 0N || val != res.invariant_factors[i] {
          return false
        }
      } else if !val.is_zero() {
        return false
      }
    }
  }
  for i = 0; i + 1 < res.rank; i = i + 1 {
    if !(res.invariant_factors[i + 1] % res.invariant_factors[i]).is_zero() {
      return false
    }
  }
  true
}

///|
/// Compute the exact integer homology group `H_k = ker(d_k) / im(d_{k+1})`
/// from two consecutive chain-complex boundary matrices
/// `d_k : C_k -> C_{k-1}` and `d_next : C_{k+1} -> C_k`.
///
/// Raises `DimensionMismatch` if `d_k.cols() != d_next.rows()`, or
/// `InvalidParameter` if `d_k * d_next != 0`.
pub fn homology_from_boundaries(
  d_k : @types.IntMat,
  d_next : @types.IntMat,
) -> HomologyGroup raise @types.LatticeError {
  if d_k.cols() != d_next.rows() {
    raise @types.DimensionMismatch(
      "homology_from_boundaries: d_k.cols() (\{d_k.cols()}) != d_next.rows() (\{d_next.rows()})",
    )
  }
  if !d_k.mul(d_next).is_zero() {
    raise @types.InvalidParameter(
      "homology_from_boundaries: boundary condition d_k * d_{k+1} == 0 violated",
    )
  }
  let snf_k = snf(d_k)
  let snf_next = snf(d_next)
  let dim_ker = d_k.cols() - snf_k.rank
  let betti = dim_ker - snf_next.rank
  let torsion : Array[BigInt] = []
  for f in snf_next.invariant_factors {
    if f > 1N {
      torsion.push(f)
    }
  }
  { betti, torsion, }
}
