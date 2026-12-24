///|
test "3-way agreement: Bareiss det/rank vs Row/Col HNF vs SNF" {
  let square_cases : Array[@types.IntMat] = [
    @types.IntMat::from_ints([[2, 4, 4], [-6, 6, 12], [10, -4, -16]]),
    @types.IntMat::from_ints([
      [0, 3, -6, 9],
      [2, -4, 8, -2],
      [-5, 1, 3, 7],
      [4, 2, -1, 5],
    ]),
    @types.IntMat::from_ints([[1, 2, 3], [4, 5, 6], [7, 8, 9]]), // singular
    @types.IntMat::from_ints([[1, 2, -1], [0, 1, 3], [2, 5, 2]]), // unimodular
  ]
  for a in square_cases {
    let d_bareiss = @arith.abs_bi(@arith.det(a))
    let r_bareiss = @arith.rank(a)
    let hr = @normal.hnf_row(a)
    let hc = @normal.hnf_col(a)
    let sr = @normal.snf(a)

    assert_true(@normal.verify_hnf_row(a, hr))
    assert_true(@normal.verify_hnf_col(a, hc))
    assert_true(@normal.verify_snf(a, sr))

    // All 4 rank computations agree
    assert_eq(hr.rank, r_bareiss)
    assert_eq(hc.rank, r_bareiss)
    assert_eq(sr.rank, r_bareiss)

    // Unimodular roundtrip inversion recovers A identically
    assert_eq(@arith.inv_unimodular(hr.u).mul(hr.h), a)
    assert_eq(hc.h.mul(@arith.inv_unimodular(hc.v)), a)
    assert_eq(
      @arith.inv_unimodular(sr.u).mul(sr.s).mul(@arith.inv_unimodular(sr.v)),
      a,
    )

    // Product of pivots equals |det(A)| when full rank, else 0
    if r_bareiss == a.rows() {
      let mut p_hr = 1N
      let mut p_hc = 1N
      let mut p_sr = 1N
      for i = 0; i < r_bareiss; i = i + 1 {
        p_hr = p_hr * hr.h.get(i, i)
        p_hc = p_hc * hc.h.get(i, i)
        p_sr = p_sr * sr.invariant_factors[i]
      }
      assert_eq(p_hr, d_bareiss)
      assert_eq(p_hc, d_bareiss)
      assert_eq(p_sr, d_bareiss)
    } else {
      assert_eq(d_bareiss, 0N)
    }
  }
}

///|
test "Diophantine solver agrees with rational Bareiss solver and HNF membership" {
  let a = @types.IntMat::from_ints([[3, -1, 2], [1, 4, -3], [2, 1, 5]])
  let rhs_list : Array[Array[BigInt]] = [
    [4N, 2N, 8N], // integral solution [1, 1, 1]
    [1N, 0N, 0N], // non-integral rational solution
    [-5N, 17N, -3N], // arbitrary test
  ]
  for b in rhs_list {
    let q_sol = @arith.solve_rational(a, b)
    let mut all_int = true
    for r in q_sol {
      if r.den() != 1N {
        all_int = false
      }
    }
    let dio = @diophantine.solve_diophantine(a, b)
    let (in_col_lat, coords) = @diophantine.lattice_contains(a.transpose(), b)
    assert_eq(in_col_lat, all_int)
    match dio {
      Infeasible => assert_false(all_int)
      Feasible(x, ker) => {
        assert_true(all_int)
        assert_eq(ker.cols(), 0)
        assert_eq(x, coords)
        for i = 0; i < x.length(); i = i + 1 {
          assert_eq(@types.BigRat::from_bigint(x[i]), q_sol[i])
        }
      }
    }
  }
}

///|
test "LLL, BKZ, SVP, and HNF preserve exact lattice and Gram determinant" {
  // Rectangular 4x5 basis (m < n) scrambled by a unimodular 4x4 matrix
  let base = @types.IntMat::from_ints([
    [1, 0, 2, -1, 3],
    [0, 2, -1, 4, 1],
    [0, 0, 3, 2, -2],
    [0, 0, 0, 5, 4],
  ])
  let u = @types.IntMat::from_ints([
    [1, 2, -1, 3],
    [0, 1, 4, -2],
    [1, 3, 4, 1],
    [0, 0, 1, 1],
  ])
  assert_true(@arith.is_unimodular(u))
  let skewed = u.mul(base)

  let lll_res = @lll.lll_reduce(skewed, options=@lll.LllOptions::strict())
  let bkz_res = @bkz.bkz_reduce(skewed, options=@bkz.BkzOptions::new(4))
  let svp_res = @bkz.svp_exact(skewed)

  assert_true(@lll.verify_lll(skewed, lll_res))
  assert_true(@arith.is_unimodular(bkz_res.transform))
  assert_eq(bkz_res.transform.mul(skewed), bkz_res.basis)

  // All three generate the exact same lattice in Z^5
  assert_true(@diophantine.lattice_equal(skewed, lll_res.basis))
  assert_true(@diophantine.lattice_equal(skewed, bkz_res.basis))

  // Gram determinant det(B * B^T) is strictly invariant
  let g_in = @arith.det(skewed.gram_matrix())
  let g_lll = @arith.det(lll_res.basis.gram_matrix())
  let g_bkz = @arith.det(bkz_res.basis.gram_matrix())
  assert_eq(g_lll, g_in)
  assert_eq(g_bkz, g_in)

  // Norm ordering: svp <= bkz <= lll
  let n_lll = @types.vec_norm_sq(lll_res.basis.row(0))
  let n_bkz = @types.vec_norm_sq(bkz_res.basis.row(0))
  assert_true(svp_res.norm_sq <= n_bkz)
  assert_true(n_bkz <= n_lll)
  assert_eq(n_bkz, svp_res.norm_sq)

  // SVP vector belongs to the original lattice
  let (in_lat, _) = @diophantine.lattice_contains(skewed, svp_res.vector)
  assert_true(in_lat)
}

///|
test "Exact CVP on rectangular 2x4 lattice beats or equals Babai and brute-force grid" {
  let b = @types.IntMat::from_ints([[3, 1, -2, 4], [5, 2, -3, 7]])
  let target = [7N, 3N, -5N, 11N]
  let babai = @bkz.cvp_babai(b, target)
  let exact = @bkz.cvp_exact(b, target)
  assert_eq(b.mul_left_vec(exact.coords), exact.closest)
  assert_true(exact.dist_sq <= babai.dist_sq)

  let mut brute_best = 1000000000N
  for c0 = -10; c0 <= 10; c0 = c0 + 1 {
    for c1 = -10; c1 <= 10; c1 = c1 + 1 {
      let v = b.mul_left_vec([BigInt::from_int(c0), BigInt::from_int(c1)])
      let dsq = @types.vec_norm_sq(@types.vec_sub(target, v))
      if dsq < brute_best {
        brute_best = dsq
      }
    }
  }
  assert_eq(exact.dist_sq, brute_best)
}

///|
test "Full 6-vertex simplicial triangulation of RP^2 yields H0=Z, H1=Z/2Z, H2=0" {
  // Minimal 6-vertex triangulation of the real projective plane RP^2 (hemi-icosahedron):
  // Vertices: 0..5 (6)
  // Edges: all 15 pairs (i, j) with 0 <= i < j <= 5 (complete graph K_6)
  // 10 triangles:
  // (0,1,2), (0,1,3), (0,2,4), (0,3,5), (0,4,5),
  // (1,2,5), (1,3,4), (1,4,5), (2,3,4), (2,3,5)
  let edges : Array[(Int, Int)] = []
  let edge_idx = Array::make(36, -1)
  for i = 0; i < 6; i = i + 1 {
    for j = i + 1; j < 6; j = j + 1 {
      edge_idx[i * 6 + j] = edges.length()
      edges.push((i, j))
    }
  }
  let tris : Array[(Int, Int, Int)] = [
    (0, 1, 2),
    (0, 1, 3),
    (0, 2, 4),
    (0, 3, 5),
    (0, 4, 5),
    (1, 2, 5),
    (1, 3, 4),
    (1, 4, 5),
    (2, 3, 4),
    (2, 3, 5),
  ]

  // d_0 : C_0 -> 0 (0 x 6 zero matrix)
  let d0 = @types.IntMat::zeros(0, 6)
  // d_1 : C_1 -> C_0 (6 x 15)
  let d1 = @types.IntMat::zeros(6, 15)
  for e = 0; e < 15; e = e + 1 {
    let (u, v) = edges[e]
    d1.set(u, e, -1N)
    d1.set(v, e, 1N)
  }
  // d_2 : C_2 -> C_1 (15 x 10): d(a,b,c) = (b,c) - (a,c) + (a,b)
  let d2 = @types.IntMat::zeros(15, 10)
  for t = 0; t < 10; t = t + 1 {
    let (a, b, c) = tris[t]
    d2.set(edge_idx[b * 6 + c], t, 1N)
    d2.set(edge_idx[a * 6 + c], t, -1N)
    d2.set(edge_idx[a * 6 + b], t, 1N)
  }
  // d_3 : 0 -> C_2 (10 x 0)
  let d3 = @types.IntMat::zeros(10, 0)

  let h0 = @normal.homology_from_boundaries(d0, d1)
  let h1 = @normal.homology_from_boundaries(d1, d2)
  let h2 = @normal.homology_from_boundaries(d2, d3)

  assert_eq(h0.betti, 1)
  assert_eq(h0.torsion, [])
  assert_eq(h1.betti, 0)
  assert_eq(h1.torsion, [2N])
  assert_eq(h2.betti, 0)
  assert_eq(h2.torsion, [])
}
