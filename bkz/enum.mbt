///|
/// Result of exact Shortest Vector Problem (SVP) enumeration.
pub struct SvpResult {
  /// Provably shortest non-zero lattice vector `v = coords^T * input_basis`.
  vector : Array[BigInt]
  /// Exact integer coordinates in the input basis.
  coords : Array[BigInt]
  /// Exact squared Euclidean norm `||vector||^2`.
  norm_sq : BigInt
  /// Number of Schnorr-Euchner enumeration tree nodes visited.
  nodes_visited : Int
} derive(Eq, Debug)

///|
/// Internal result of exact projected SVP enumeration on GSO block `[start..end]`.
pub struct ProjectedSvpResult {
  /// Primitive integer coefficient vector of length `end - start + 1`.
  coords : Array[BigInt]
  /// Exact projected squared norm `||pi_start(sum_r coords[r] b_{start+r})||^2`.
  proj_norm_sq : @types.BigRat
  /// Number of enumeration tree nodes visited.
  nodes_visited : Int
} derive(Eq, Debug)

///|
/// Exact Schnorr-Euchner enumeration finding a shortest non-zero projected
/// lattice vector in the projected sublattice spanned by basis indices
/// `[start .. end]` (inclusive).
pub fn enum_projected_svp(
  gso : @lll.GsoResult,
  start : Int,
  end : Int,
  max_nodes? : Int = 200000,
) -> ProjectedSvpResult raise @types.LatticeError {
  let m = gso.b_star_sq.length()
  if start < 0 || end < start || end >= m {
    raise @types.IndexOutOfBounds(
      "enum_projected_svp: invalid block [\{start}, \{end}] for rank \{m}",
    )
  }
  if max_nodes <= 0 {
    raise @types.InvalidParameter(
      "enum_projected_svp: max_nodes must be positive",
    )
  }
  let d = end - start + 1
  let best_x = Array::make(d, 0N)
  best_x[0] = 1N
  let mut best_sq = gso.b_star_sq[start]
  let cur_x = Array::make(d, 0N)
  let mut nodes = 0

  fn dfs(
    level : Int,
    partial_sq : @types.BigRat,
    all_zero_above : Bool,
  ) -> Unit raise @types.LatticeError {
    // Compute projection center: -sum_{r=level+1}^{d-1} cur_x[r] * mu[start+r][start+level]
    let mut center = @types.BigRat::zero()
    for r = level + 1; r < d; r = r + 1 {
      if !cur_x[r].is_zero() {
        center = center -
          @types.BigRat::from_bigint(cur_x[r]) *
          gso.mu[start + r][start + level]
      }
    }
    let c0 = center.round_nearest()
    let c0_rat = @types.BigRat::from_bigint(c0)
    // Schnorr-Euchner zigzag step direction: moves in strictly non-decreasing |v - center|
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

      // Symmetry breaking: if all higher coordinates are zero, only explore cand >= 0
      // (and at level 0, skip the all-zero vector).
      if all_zero_above && cand < 0N {
        // Check if even cand >= 0 would already exceed bound; since center == 0 here,
        // c0 == 0, init_dir == 1, step 1 -> 0, step 2 -> +1, step 3 -> -1 (skip).
        continue
      }
      if all_zero_above && level == 0 && cand.is_zero() {
        continue
      }

      let diff = @types.BigRat::from_bigint(cand) - center
      let new_sq = partial_sq + diff * diff * gso.b_star_sq[start + level]
      if new_sq >= best_sq {
        // Because |cand - center| is non-decreasing in Schnorr-Euchner order,
        // all further candidates at this level also have new_sq >= best_sq.
        break
      }

      nodes = nodes + 1
      if nodes > max_nodes {
        raise @types.BudgetExceeded(
          "enum_projected_svp: exceeded max_nodes (\{max_nodes})",
        )
      }

      cur_x[level] = cand
      let next_zero = all_zero_above && cand.is_zero()
      if level == 0 {
        if !next_zero && new_sq < best_sq {
          best_sq = new_sq
          for i = 0; i < d; i = i + 1 {
            best_x[i] = cur_x[i]
          }
        }
      } else {
        dfs(level - 1, new_sq, next_zero)
      }
    }
    cur_x[level] = 0N
  }

  dfs(d - 1, @types.BigRat::zero(), true)
  let prim = @arith.primitive_part(best_x)
  // If primitive_part shrank gcd > 1, scale projected squared norm accordingly
  let g = @arith.vec_gcd(best_x)
  let final_sq = if g > 1N {
    best_sq.div(@types.BigRat::from_bigint(g * g))
  } else {
    best_sq
  }
  { coords: prim, proj_norm_sq: final_sq, nodes_visited: nodes, }
}

///|
/// Solve the exact Shortest Vector Problem (SVP) on a full-row-rank lattice
/// basis by LLL preprocessing (`delta = 99/100`) followed by exact
/// Schnorr-Euchner enumeration.
pub fn svp_exact(
  basis : @types.IntMat,
  max_nodes? : Int = 200000,
) -> SvpResult raise @types.LatticeError {
  let lll_res = @lll.lll_reduce(basis, options=@lll.LllOptions::strict())
  let gso = @lll.gram_schmidt_exact(lll_res.basis)
  let m = lll_res.basis.rows()
  let proj = enum_projected_svp(gso, 0, m - 1, max_nodes~)
  let vector = lll_res.basis.mul_left_vec(proj.coords)
  let coords = lll_res.transform.mul_left_vec(proj.coords)
  let norm_sq = @types.vec_norm_sq(vector)
  { vector, coords, norm_sq, nodes_visited: proj.nodes_visited, }
}
