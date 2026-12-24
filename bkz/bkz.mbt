///|
/// Configuration parameters for exact-arithmetic BKZ block reduction.
pub struct BkzOptions {
  /// Block size `beta >= 2` (`beta == 2` reduces to LLL; larger `beta` yields shorter bases).
  block_size : Int
  /// Lovasz parameter `delta` strictly in `(1/4, 1)` (default `99/100`).
  delta : @types.BigRat
  /// Maximum number of full BKZ tours over the basis.
  max_tours : Int
  /// Maximum enumeration nodes per block SVP call.
  max_enum_nodes : Int
} derive(Eq, Debug)

///|
/// Default BKZ options (`block_size = 6`, `delta = 99/100`, `max_tours = 20`,
/// `max_enum_nodes = 200_000`).
pub fn BkzOptions::default() -> BkzOptions raise @types.LatticeError {
  {
    block_size: 6,
    delta: @types.BigRat::from_ints(99, 100),
    max_tours: 20,
    max_enum_nodes: 200000,
  }
}

///|
/// Construct validated BKZ options.
pub fn BkzOptions::new(
  block_size : Int,
  delta? : @types.BigRat,
  max_tours? : Int = 20,
  max_enum_nodes? : Int = 200000,
) -> BkzOptions raise @types.LatticeError {
  if block_size < 2 {
    raise @types.InvalidParameter(
      "BkzOptions::new: block_size must be >= 2, got \{block_size}",
    )
  }
  let d = match delta {
    Some(v) => v
    None => @types.BigRat::from_ints(99, 100)
  }
  let quarter = @types.BigRat::from_ints(1, 4)
  let one = @types.BigRat::one()
  if d <= quarter || d >= one {
    raise @types.InvalidParameter("BkzOptions::new: delta must lie in (1/4, 1)")
  }
  if max_tours <= 0 || max_enum_nodes <= 0 {
    raise @types.InvalidParameter(
      "BkzOptions::new: max_tours and max_enum_nodes must be positive",
    )
  }
  { block_size, delta: d, max_tours, max_enum_nodes, }
}

///|
/// Result of exact BKZ block lattice reduction:
/// `basis == transform * input` with `|det(transform)| == 1`.
pub struct BkzResult {
  /// BKZ-reduced row basis (`m x n`).
  basis : @types.IntMat
  /// Unimodular transformation (`m x m`) satisfying `transform * input == basis`.
  transform : @types.IntMat
  /// Number of completed BKZ tours.
  tours : Int
  /// Number of block vector insertions performed.
  insertions : Int
  /// Total Schnorr-Euchner enumeration nodes visited across all blocks.
  nodes_visited : Int
} derive(Eq, Debug)

///|
/// Complete a primitive non-zero integer vector `p` (`vec_gcd(p) == 1`) to a
/// `d x d` unimodular matrix `W` (`det(W) == 1`) whose row `0` equals `p`.
///
/// Uses exact 2x2 determinant-1 elementary rotations from bottom to top:
/// if `E_1 * ... * E_r * p^T = e_0`, then `W = (E_1^{-1})^T * ... * (E_r^{-1})^T`
/// has `det(W) = 1` and row `0` equal to `p`.
fn complete_primitive_row_unimodular(
  p : Array[BigInt],
) -> @types.IntMat raise @types.LatticeError {
  let d = p.length()
  let col = p.copy()
  // Track W starting from I_d; right-multiply by (E_k^{-1})^T at each step.
  let w = @types.IntMat::identity(d).to_rows()
  let mut i = d - 1
  while i >= 1 {
    let a = col[i - 1]
    let b = col[i]
    if !b.is_zero() {
      let (g, s, t) = @arith.ext_gcd(a, b)
      // E = [[s, t], [-b/g, a/g]] has det = (s*a + t*b)/g = +1 and E*[a,b]^T = [g, 0]^T
      // E^{-1} = [[a/g, -t], [b/g, s]]
      // (E^{-1})^T = [[a/g, b/g], [-t, s]]
      let ag = a / g
      let bg = b / g
      col[i - 1] = g
      col[i] = 0N
      // Right-multiply W's columns (i-1, i) by [[ag, bg], [-t, s]]
      for r = 0; r < d; r = r + 1 {
        let w0 = w[r][i - 1]
        let w1 = w[r][i]
        w[r][i - 1] = w0 * ag - w1 * t
        w[r][i] = w0 * bg + w1 * s
      }
    }
    i = i - 1
  }
  // Ensure col[0] == +1 (if col[0] == -1, negate row 0 and column 0 preserves det;
  // simpler: negate column 0 of W so row 0 becomes +p and |det(W)| == 1).
  if col[0] < 0N {
    for r = 0; r < d; r = r + 1 {
      w[r][0] = -w[r][0]
    }
  }
  @types.IntMat::from_rows(w)
}

///|
/// Run exact-arithmetic BKZ (Block Korkine-Zolotarev) lattice basis reduction
/// on a full-row-rank `m x n` integer basis.
///
/// Every block insertion uses an exact unimodular completion of the enumerated
/// shortest projected vector followed by LLL cleanup, guaranteeing that the
/// returned `transform` is always unimodular (`|det(transform)| == 1`) and
/// `transform * basis == result.basis`.
pub fn bkz_reduce(
  basis : @types.IntMat,
  options? : BkzOptions,
) -> BkzResult raise @types.LatticeError {
  let opts = match options {
    Some(o) => o
    None => BkzOptions::default()
  }
  if opts.block_size < 2 {
    raise @types.InvalidParameter("bkz_reduce: block_size must be >= 2")
  }
  let lll_opts = @lll.LllOptions::new(opts.delta)
  let init = @lll.lll_reduce(basis, options=lll_opts)
  let mut cur_b = init.basis
  let mut cur_u = init.transform
  let m = cur_b.rows()
  if m <= 2 || opts.block_size <= 2 {
    return {
      basis: cur_b,
      transform: cur_u,
      tours: 1,
      insertions: 0,
      nodes_visited: 0,
    }
  }

  let mut tours = 0
  let mut insertions = 0
  let mut total_nodes = 0
  while tours < opts.max_tours {
    tours = tours + 1
    let mut changed = false
    for j = 0; j < m - 1; j = j + 1 {
      let k = if j + opts.block_size - 1 < m - 1 {
        j + opts.block_size - 1
      } else {
        m - 1
      }
      if k <= j {
        continue
      }
      let gso = @lll.gram_schmidt_exact(cur_b)
      let svp = enum_projected_svp(gso, j, k, max_nodes=opts.max_enum_nodes)
      total_nodes = total_nodes + svp.nodes_visited
      // Strictly shorter projected vector found iff proj_norm_sq < b_star_sq[j]
      if svp.proj_norm_sq < gso.b_star_sq[j] {
        let d = k - j + 1
        let w = complete_primitive_row_unimodular(svp.coords)
        // Build block-embedded unimodular transform M_block on rows [j..k]
        let b_block = cur_b.submatrix(j, k + 1, 0, cur_b.cols())
        let u_block = cur_u.submatrix(j, k + 1, 0, m)
        let new_b_block = w.mul(b_block)
        let new_u_block = w.mul(u_block)
        for r = 0; r < d; r = r + 1 {
          for c = 0; c < cur_b.cols(); c = c + 1 {
            cur_b.set(j + r, c, new_b_block.get(r, c))
          }
          for c = 0; c < m; c = c + 1 {
            cur_u.set(j + r, c, new_u_block.get(r, c))
          }
        }
        // Re-LLL the updated basis and compose unimodular transforms
        let cleaned = @lll.lll_reduce(cur_b, options=lll_opts)
        cur_b = cleaned.basis
        cur_u = cleaned.transform.mul(cur_u)
        insertions = insertions + 1
        changed = true
      }
    }
    if !changed {
      break
    }
  }
  {
    basis: cur_b,
    transform: cur_u,
    tours,
    insertions,
    nodes_visited: total_nodes,
  }
}
