///|
/// Result of Closest Vector Problem (CVP) approximation or exact enumeration.
pub struct CvpResult {
  /// Closest lattice vector found (`closest == coords^T * input_basis`).
  closest : Array[BigInt]
  /// Exact integer coordinates in the input basis.
  coords : Array[BigInt]
  /// Exact squared Euclidean distance `||target - closest||^2`.
  dist_sq : BigInt
  /// Number of enumeration nodes visited (`0` for Babai nearest plane).
  nodes_visited : Int
} derive(Eq, Debug)

///|
fn rat_dot(a : Array[@types.BigRat], b : Array[@types.BigRat]) -> @types.BigRat {
  let mut acc = @types.BigRat::zero()
  for i = 0; i < a.length(); i = i + 1 {
    acc = acc + a[i] * b[i]
  }
  acc
}

///|
/// Babai's nearest-plane CVP algorithm directly on the given `basis` (no
/// internal LLL preprocessing) using exact rational Gram-Schmidt.
pub fn cvp_babai_raw(
  basis : @types.IntMat,
  target : Array[BigInt],
) -> CvpResult raise @types.LatticeError {
  let m = basis.rows()
  let n = basis.cols()
  if m == 0 || n == 0 {
    raise @types.EmptyInput("cvp_babai_raw: empty basis")
  }
  if target.length() != n {
    raise @types.DimensionMismatch(
      "cvp_babai_raw: target length \{target.length()} != ambient dimension \{n}",
    )
  }
  let gso = @lll.gram_schmidt_exact(basis)
  let w : Array[@types.BigRat] = Array(capacity=n)
  for j = 0; j < n; j = j + 1 {
    w.push(@types.BigRat::from_bigint(target[j]))
  }
  let coords = Array::make(m, 0N)
  let rows = basis.to_rows()
  let mut i = m - 1
  while i >= 0 {
    let coef = rat_dot(w, gso.b_star[i]).div(gso.b_star_sq[i])
    let ci = coef.round_nearest()
    coords[i] = ci
    if !ci.is_zero() {
      let ci_rat = @types.BigRat::from_bigint(ci)
      for j = 0; j < n; j = j + 1 {
        w[j] = w[j] - ci_rat * @types.BigRat::from_bigint(rows[i][j])
      }
    }
    i = i - 1
  }
  let closest = basis.mul_left_vec(coords)
  let diff = @types.vec_sub(target, closest)
  let dist_sq = @types.vec_norm_sq(diff)
  { closest, coords, dist_sq, nodes_visited: 0, }
}

///|
/// Babai's nearest-plane CVP algorithm with automatic LLL (`delta = 99/100`)
/// basis preprocessing, mapping coordinates back to the original input basis.
pub fn cvp_babai(
  basis : @types.IntMat,
  target : Array[BigInt],
) -> CvpResult raise @types.LatticeError {
  if target.length() != basis.cols() {
    raise @types.DimensionMismatch(
      "cvp_babai: target length \{target.length()} != ambient dimension \{basis.cols()}",
    )
  }
  let lll_res = @lll.lll_reduce(basis, options=@lll.LllOptions::strict())
  let raw = cvp_babai_raw(lll_res.basis, target)
  let orig_coords = lll_res.transform.mul_left_vec(raw.coords)
  {
    closest: raw.closest,
    coords: orig_coords,
    dist_sq: raw.dist_sq,
    nodes_visited: 0,
  }
}

///|
/// Provably exact Closest Vector Problem (CVP) solver: preprocesses `basis`
/// with LLL (`delta = 99/100`), seeds the search radius with Babai's nearest
/// plane, and runs exact rational Schnorr-Euchner tree enumeration.
///
/// Works for both full-dimension (`m == n`) and lower-rank (`m < n`) lattices.
pub fn cvp_exact(
  basis : @types.IntMat,
  target : Array[BigInt],
  max_nodes? : Int = 200000,
) -> CvpResult raise @types.LatticeError {
  let m = basis.rows()
  let n = basis.cols()
  if m == 0 || n == 0 {
    raise @types.EmptyInput("cvp_exact: empty basis")
  }
  if target.length() != n {
    raise @types.DimensionMismatch(
      "cvp_exact: target length \{target.length()} != ambient dimension \{n}",
    )
  }
  if max_nodes <= 0 {
    raise @types.InvalidParameter("cvp_exact: max_nodes must be positive")
  }
  let lll_res = @lll.lll_reduce(basis, options=@lll.LllOptions::strict())
  let b_red = lll_res.basis
  let gso = @lll.gram_schmidt_exact(b_red)
  let babai = cvp_babai_raw(b_red, target)

  // Decompose target into GSO coordinates t_proj[l] = <target, b_star[l]> / ||b_star[l]||^2
  let t_rat : Array[@types.BigRat] = Array(capacity=n)
  for j = 0; j < n; j = j + 1 {
    t_rat.push(@types.BigRat::from_bigint(target[j]))
  }
  let t_proj : Array[@types.BigRat] = Array(capacity=m)
  let mut in_span_t_sq = @types.BigRat::zero()
  for l = 0; l < m; l = l + 1 {
    let tp = rat_dot(t_rat, gso.b_star[l]).div(gso.b_star_sq[l])
    t_proj.push(tp)
    in_span_t_sq = in_span_t_sq + tp * tp * gso.b_star_sq[l]
  }
  let orth_sq = @types.BigRat::from_bigint(@types.vec_norm_sq(target)) -
    in_span_t_sq

  // Initialize exact in-span radius bound from Babai's solution
  let mut best_in_span_sq = @types.BigRat::from_bigint(babai.dist_sq) - orth_sq
  let best_c = babai.coords.copy()
  let cur_c = Array::make(m, 0N)
  let mut nodes = 0

  if !best_in_span_sq.is_zero() {
    fn dfs(
      level : Int,
      partial_sq : @types.BigRat,
    ) -> Unit raise @types.LatticeError {
      let mut center = t_proj[level]
      for r = level + 1; r < m; r = r + 1 {
        if !cur_c[r].is_zero() {
          center = center -
            @types.BigRat::from_bigint(cur_c[r]) * gso.mu[r][level]
        }
      }
      let c0 = center.round_nearest()
      let c0_rat = @types.BigRat::from_bigint(c0)
      let init_dir : BigInt = if center >= c0_rat { 1N } else { -1N }
      let mut step = 0
      while true {
        let cand : BigInt = if step == 0 {
          c0
        } else {
          let mag = BigInt::from_int((step + 1) / 2)
          if step % 2 == 1 {
            c0 + init_dir * mag
          } else {
            c0 - init_dir * mag
          }
        }
        step = step + 1

        let diff = @types.BigRat::from_bigint(cand) - center
        let new_sq = partial_sq + diff * diff * gso.b_star_sq[level]
        if new_sq >= best_in_span_sq {
          break
        }

        nodes = nodes + 1
        if nodes > max_nodes {
          raise @types.BudgetExceeded(
            "cvp_exact: exceeded max_nodes (\{max_nodes})",
          )
        }

        cur_c[level] = cand
        if level == 0 {
          if new_sq < best_in_span_sq {
            best_in_span_sq = new_sq
            for i = 0; i < m; i = i + 1 {
              best_c[i] = cur_c[i]
            }
          }
        } else {
          dfs(level - 1, new_sq)
        }
      }
      cur_c[level] = 0N
    }

    dfs(m - 1, @types.BigRat::zero())
  }

  let closest = b_red.mul_left_vec(best_c)
  let orig_coords = lll_res.transform.mul_left_vec(best_c)
  let diff = @types.vec_sub(target, closest)
  let dist_sq = @types.vec_norm_sq(diff)
  { closest, coords: orig_coords, dist_sq, nodes_visited: nodes, }
}
