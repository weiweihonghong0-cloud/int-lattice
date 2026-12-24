///|
test "Exact SVP enumeration matches brute-force search on 3D lattice" {
  let b = @types.IntMat::from_ints([[1, 1, 1], [-1, 0, 2], [3, 5, 6]])
  let svp = svp_exact(b)
  assert_eq(b.mul_left_vec(svp.coords), svp.vector)
  assert_eq(@types.vec_norm_sq(svp.vector), svp.norm_sq)
  assert_eq(svp.norm_sq, 1N)

  // Non-trivial 3D lattice (det = 19) verified against exhaustive integer box
  let b2 = @types.IntMat::from_ints([[1, 0, 0], [0, 1, 0], [5, 7, 19]])
  let svp2 = svp_exact(b2)
  assert_eq(b2.mul_left_vec(svp2.coords), svp2.vector)
  // Independent brute-force check over c0, c1, c2 in [-6, 6]
  let mut brute_best = 1000000000N
  for c0 = -6; c0 <= 6; c0 = c0 + 1 {
    for c1 = -6; c1 <= 6; c1 = c1 + 1 {
      for c2 = -2; c2 <= 2; c2 = c2 + 1 {
        if c0 == 0 && c1 == 0 && c2 == 0 {
          continue
        }
        let v = b2.mul_left_vec([
          BigInt::from_int(c0),
          BigInt::from_int(c1),
          BigInt::from_int(c2),
        ])
        let nsq = @types.vec_norm_sq(v)
        if nsq < brute_best {
          brute_best = nsq
        }
      }
    }
  }
  assert_eq(svp2.norm_sq, brute_best)
}

///|
test "Babai nearest-plane and exact Schnorr-Euchner CVP" {
  let b = @types.IntMat::from_ints([[1, 0, 0], [0, 1, 0], [7, 11, 29]])
  let target = [3N, 5N, 14N]
  let babai = cvp_babai(b, target)
  let exact = cvp_exact(b, target)

  assert_eq(b.mul_left_vec(babai.coords), babai.closest)
  assert_eq(b.mul_left_vec(exact.coords), exact.closest)
  assert_true(exact.dist_sq <= babai.dist_sq)

  // Verify exact CVP beats or matches every point in a wide brute-force box
  for c0 = -15; c0 <= 15; c0 = c0 + 1 {
    for c1 = -15; c1 <= 15; c1 = c1 + 1 {
      for c2 = -2; c2 <= 2; c2 = c2 + 1 {
        let v = b.mul_left_vec([
          BigInt::from_int(c0),
          BigInt::from_int(c1),
          BigInt::from_int(c2),
        ])
        let dsq = @types.vec_norm_sq(@types.vec_sub(target, v))
        assert_true(exact.dist_sq <= dsq)
      }
    }
  }

  // Exact target on the lattice itself gives dist_sq == 0
  let on_lat = b.mul_left_vec([2N, -3N, 1N])
  let exact0 = cvp_exact(b, on_lat)
  assert_eq(exact0.dist_sq, 0N)
  assert_eq(exact0.closest, on_lat)
}

///|
test "BKZ block reduction preserves unimodularity and improves/matches LLL" {
  // 6D skewed knapsack-style lattice
  let b = @types.IntMat::from_ints([
    [1, 0, 0, 0, 0, 293],
    [0, 1, 0, 0, 0, 419],
    [0, 0, 1, 0, 0, 613],
    [0, 0, 0, 1, 0, 751],
    [0, 0, 0, 0, 1, 907],
    [0, 0, 0, 0, 0, 1327],
  ])
  let lll_res = @lll.lll_reduce(b, options=@lll.LllOptions::strict())
  let bkz_res = bkz_reduce(b, options=BkzOptions::new(6))

  assert_true(@arith.is_unimodular(bkz_res.transform))
  assert_eq(bkz_res.transform.mul(b), bkz_res.basis)
  assert_eq(
    @arith.abs_bi(@arith.det(bkz_res.basis)),
    @arith.abs_bi(@arith.det(b)),
  )
  let n_lll = @types.vec_norm_sq(lll_res.basis.row(0))
  let n_bkz = @types.vec_norm_sq(bkz_res.basis.row(0))
  assert_true(n_bkz <= n_lll)
  // Full-block BKZ-6 must achieve the exact SVP norm
  let svp = svp_exact(b)
  assert_eq(n_bkz, svp.norm_sq)
}
