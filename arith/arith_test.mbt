///|
test "Euclidean arithmetic, ext_gcd, rounding, and isqrt" {
  assert_eq(gcd(48N, 18N), 6N)
  assert_eq(gcd(-48N, 18N), 6N)
  assert_eq(gcd(0N, -7N), 7N)
  assert_eq(lcm(12N, 18N), 36N)
  assert_eq(lcm(0N, 18N), 0N)

  let pairs = [
    (240N, 46N),
    (-240N, 46N),
    (240N, -46N),
    (-240N, -46N),
    (0N, -9N),
  ]
  for pair in pairs {
    let (a, b) = pair
    let (g, x, y) = ext_gcd(a, b)
    assert_true(g >= 0N)
    assert_eq(g, gcd(a, b))
    assert_eq(a * x + b * y, g)
  }

  let (q1, r1) = div_rem_euclid(-7N, 3N)
  assert_eq(q1, -3N)
  assert_eq(r1, 2N)
  let (q2, r2) = div_rem_euclid(-7N, -3N)
  assert_eq(q2, 3N)
  assert_eq(r2, 2N)

  let (qf, rf) = div_rem_floor(-7N, 3N)
  assert_eq(qf, -3N)
  assert_eq(rf, 2N)
  assert_eq(round_div_nearest(3N, 2N), 2N)
  assert_eq(round_div_nearest(-3N, 2N), -1N)
  assert_eq(round_div_nearest(-5N, 3N), -2N)

  assert_eq(isqrt(0N), 0N)
  assert_eq(isqrt(1N), 1N)
  assert_eq(isqrt(99N), 9N)
  assert_eq(isqrt(100N), 10N)
  let huge = 123456789012345678901234567890N
  assert_eq(isqrt(huge * huge), huge)
  assert_eq(isqrt(huge * huge + 2N * huge), huge)
  assert_eq(primitive_part([12N, -18N, 30N]), [2N, -3N, 5N])
}

///|
test "Bareiss determinant, rank, unimodular inverse, and rational solver" {
  // 4x4 Vandermonde matrix with x = [1, 2, 3, 5]
  // det = (2-1)(3-1)(5-1)(3-2)(5-2)(5-3) = 1*2*4*1*3*2 = 48
  let v = @types.IntMat::from_ints([
    [1, 1, 1, 1],
    [1, 2, 4, 8],
    [1, 3, 9, 27],
    [1, 5, 25, 125],
  ])
  assert_eq(det(v), 48N)
  assert_eq(rank(v), 4)
  assert_false(is_unimodular(v))

  // Singular matrix with zero pivot requiring row swap
  let s = @types.IntMat::from_ints([[0, 1, 2], [1, 2, 3], [1, 3, 5]])
  assert_eq(det(s), 0N)
  assert_eq(rank(s), 2)

  // Rectangular rank
  let rect = @types.IntMat::from_ints([[1, 2, 3, 4], [2, 4, 6, 8], [0, 1, 1, 1]])
  assert_eq(rank(rect), 2)

  // Unimodular matrix (det = 1)
  let u = @types.IntMat::from_ints([[1, 2, -1], [0, 1, 3], [2, 5, 2]])
  assert_eq(abs_bi(det(u)), 1N)
  assert_true(is_unimodular(u))
  let uinv = inv_unimodular(u)
  assert_true(u.mul(uinv).is_identity())
  assert_true(uinv.mul(u).is_identity())

  // Exact rational solve on Vandermonde system
  let b = [10N, 23N, 62N, 266N]
  let x = solve_rational(v, b)
  // Verify exact substitution A * x == b
  for i = 0; i < 4; i = i + 1 {
    let mut sum = @types.BigRat::zero()
    for j = 0; j < 4; j = j + 1 {
      sum = sum + @types.BigRat::from_bigint(v.get(i, j)) * x[j]
    }
    assert_eq(sum, @types.BigRat::from_bigint(b[i]))
  }
}
