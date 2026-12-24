///|
test "Audit: degenerate 0x0, 0x3, 3x0, 1x1, and all-zero matrices" {
  let z00 = @types.IntMat::zeros(0, 0)
  assert_eq(@arith.det(z00), 1N)
  assert_eq(@arith.rank(z00), 0)
  assert_true(@arith.is_unimodular(z00))
  assert_true(@arith.inv_unimodular(z00).is_identity())
  assert_true(@normal.verify_hnf_row(z00, @normal.hnf_row(z00)))
  assert_true(@normal.verify_snf(z00, @normal.snf(z00)))

  let z03 = @types.IntMat::zeros(0, 3)
  assert_eq(@arith.rank(z03), 0)
  assert_true(@normal.verify_hnf_row(z03, @normal.hnf_row(z03)))
  assert_true(@normal.verify_snf(z03, @normal.snf(z03)))
  let ker03 = @diophantine.int_kernel(z03)
  assert_eq(ker03.rows(), 3)
  assert_eq(ker03.cols(), 3)

  let z30 = @types.IntMat::zeros(3, 0)
  assert_eq(@arith.rank(z30), 0)
  assert_true(@normal.verify_hnf_col(z30, @normal.hnf_col(z30)))
  assert_true(@normal.verify_snf(z30, @normal.snf(z30)))

  let z34 = @types.IntMat::zeros(3, 4)
  assert_eq(@arith.rank(z34), 0)
  assert_eq(@normal.hnf_row(z34).rank, 0)
  assert_eq(@normal.snf(z34).rank, 0)
  assert_eq(@diophantine.solve_diophantine(z34, [0N, 0N, 1N]), Infeasible)
  match @diophantine.solve_diophantine(z34, [0N, 0N, 0N]) {
    Infeasible => fail("0*x = 0 must be feasible")
    Feasible(x0, ker) => {
      assert_true(@types.vec_is_zero(x0))
      assert_eq(ker.cols(), 4)
    }
  }

  let m1 = @types.IntMat::from_ints([[-7]])
  assert_eq(@arith.det(m1), -7N)
  let hr1 = @normal.hnf_row(m1)
  assert_true(@normal.verify_hnf_row(m1, hr1))
  assert_eq(hr1.h.get(0, 0), 7N)
  let sr1 = @normal.snf(m1)
  assert_true(@normal.verify_snf(m1, sr1))
  assert_eq(sr1.invariant_factors, [7N])
  let lll1 = @lll.lll_reduce(m1)
  assert_true(@lll.verify_lll(m1, lll1))
  let bkz1 = @bkz.bkz_reduce(m1)
  assert_eq(bkz1.basis, m1)
}

///|
test "Audit: 128-bit BigInt overflow-free exact HNF, SNF, LLL, and CVP" {
  // Construct 3x3 basis with entries exceeding 2^100 (impossible in Int64 or Double)
  let big = 1N << 100
  let base = @types.IntMat::from_rows([
    [big + 3N, 2N, -5N],
    [1N, big + 7N, 4N],
    [-2N, 3N, big + 11N],
  ])
  let u = @types.IntMat::from_ints([[1, 2, -1], [0, 1, 3], [2, 5, 2]])
  let scrambled = u.mul(base)

  let hr = @normal.hnf_row(scrambled)
  assert_true(@normal.verify_hnf_row(scrambled, hr))
  let sr = @normal.snf(scrambled)
  assert_true(@normal.verify_snf(scrambled, sr))
  let d_bareiss = @arith.abs_bi(@arith.det(scrambled))
  let mut p_snf = 1N
  for f in sr.invariant_factors {
    p_snf = p_snf * f
  }
  assert_eq(p_snf, d_bareiss)

  let lll_res = @lll.lll_reduce(scrambled, options=@lll.LllOptions::strict())
  assert_true(@lll.verify_lll(scrambled, lll_res))
  assert_eq(
    @arith.abs_bi(@arith.det(lll_res.basis)),
    @arith.abs_bi(@arith.det(base)),
  )

  // Perturb a huge lattice point by [1, -1, 2] and recover it exactly via CVP
  let true_c = [3N, -2N, 5N]
  let pt = scrambled.mul_left_vec(true_c)
  let target = @types.vec_add(pt, [1N, -1N, 2N])
  let cvp = @bkz.cvp_exact(scrambled, target)
  assert_eq(cvp.closest, pt)
  assert_eq(cvp.coords, true_c)
  assert_eq(cvp.dist_sq, 6N)
}

///|
test "Audit: all invalid parameter, dimension, and budget error guards" {
  // Negative dimension
  try {
    let _ = @types.IntMat::zeros(-1, 2)
  } catch {
    @types.InvalidDimension(_) => ()
    _ => fail("expected InvalidDimension")
  } noraise {
    _ => fail("expected error")
  }

  // Ragged rows
  try {
    let _ = @types.IntMat::from_ints([[1, 2], [3]])
  } catch {
    @types.DimensionMismatch(_) => ()
    _ => fail("expected DimensionMismatch")
  } noraise {
    _ => fail("expected error")
  }

  // Out of bounds
  try {
    let m = @types.IntMat::identity(2)
    let _ = m.get(2, 0)
  } catch {
    @types.IndexOutOfBounds(_) => ()
    _ => fail("expected IndexOutOfBounds")
  } noraise {
    _ => fail("expected error")
  }

  // Non-unimodular inverse
  try {
    let _ = @arith.inv_unimodular(@types.IntMat::from_ints([[2, 0], [0, 1]]))
  } catch {
    @types.SingularMatrix(_) => ()
    _ => fail("expected SingularMatrix")
  } noraise {
    _ => fail("expected error")
  }

  // Negative isqrt
  try {
    let _ = @arith.isqrt(-4N)
  } catch {
    @types.InvalidParameter(_) => ()
    _ => fail("expected InvalidParameter")
  } noraise {
    _ => fail("expected error")
  }

  // Invalid chain complex d_1 * d_2 != 0
  try {
    let _ = @normal.homology_from_boundaries(
      @types.IntMat::from_ints([[1, 0]]),
      @types.IntMat::from_ints([[1], [0]]),
    )
  } catch {
    @types.InvalidParameter(_) => ()
    _ => fail("expected InvalidParameter")
  } noraise {
    _ => fail("expected error")
  }

  // Invalid LLL delta bounds (<= 1/4 or >= 1)
  try {
    let _ = @lll.LllOptions::new(@types.BigRat::from_ints(1, 4))
  } catch {
    @types.InvalidParameter(_) => ()
    _ => fail("expected InvalidParameter")
  } noraise {
    _ => fail("expected error")
  }
  try {
    let _ = @lll.LllOptions::new(@types.BigRat::one())
  } catch {
    @types.InvalidParameter(_) => ()
    _ => fail("expected InvalidParameter")
  } noraise {
    _ => fail("expected error")
  }

  // Linearly dependent basis for LLL
  try {
    let dep = @types.IntMat::from_ints([[1, 2, 3], [2, 4, 6]])
    let _ = @lll.lll_reduce(dep)
  } catch {
    @types.NotFullRowRank(_) => ()
    _ => fail("expected NotFullRowRank")
  } noraise {
    _ => fail("expected error")
  }

  // Budget exceeded in LLL
  try {
    let b = @types.IntMat::from_ints([
      [1, 0, 0, 293],
      [0, 1, 0, 419],
      [0, 0, 1, 613],
      [0, 0, 0, 1327],
    ])
    let _ = @lll.lll_reduce(
      b,
      options=@lll.LllOptions::new(
        @types.BigRat::from_ints(99, 100),
        max_swaps=1,
      ),
    )
  } catch {
    @types.BudgetExceeded(_) => ()
    _ => fail("expected BudgetExceeded")
  } noraise {
    _ => fail("expected error")
  }

  // Invalid BKZ block size
  try {
    let _ = @bkz.BkzOptions::new(1)
  } catch {
    @types.InvalidParameter(_) => ()
    _ => fail("expected InvalidParameter")
  } noraise {
    _ => fail("expected error")
  }

  // Sublattice not contained in superlattice
  try {
    let _ = @diophantine.sublattice_index(
      @types.IntMat::from_ints([[2, 0], [0, 2]]),
      @types.IntMat::from_ints([[1, 0], [0, 1]]),
    )
  } catch {
    @types.InvalidParameter(_) => ()
    _ => fail("expected InvalidParameter")
  } noraise {
    _ => fail("expected error")
  }
}

///|
test "Audit: BKZ insertion strictly improves or matches weak-delta LLL on 7D knapsack lattice" {
  let b = @types.IntMat::from_ints([
    [2, 0, 0, 0, 0, 0, 1031],
    [0, 2, 0, 0, 0, 0, 1453],
    [0, 0, 2, 0, 0, 0, 1987],
    [0, 0, 0, 2, 0, 0, 2311],
    [0, 0, 0, 0, 2, 0, 2749],
    [0, 0, 0, 0, 0, 2, 3167],
    [1, 1, 1, 1, 1, 1, 5673],
  ])
  let weak_lll = @lll.lll_reduce(
    b,
    options=@lll.LllOptions::new(@types.BigRat::from_ints(3, 4)),
  )
  let bkz = @bkz.bkz_reduce(b, options=@bkz.BkzOptions::new(7))
  assert_true(@lll.verify_lll(b, weak_lll))
  assert_true(@arith.is_unimodular(bkz.transform))
  assert_eq(bkz.transform.mul(b), bkz.basis)
  let n_weak = @types.vec_norm_sq(weak_lll.basis.row(0))
  let n_bkz = @types.vec_norm_sq(bkz.basis.row(0))
  assert_true(n_bkz <= n_weak)
  // Full-block BKZ-7 matches exact SVP
  let svp = @bkz.svp_exact(b)
  assert_eq(n_bkz, svp.norm_sq)
}
