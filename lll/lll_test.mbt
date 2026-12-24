///|
test "Exact LLL reduction on classical skewed 3D and 4D bases" {
  // Classical Cohen / Hoffstein-Pipher-Silverman skewed 3D basis
  let b = @types.IntMat::from_ints([[1, 1, 1], [-1, 0, 2], [3, 5, 6]])
  let res = lll_reduce(b)
  assert_true(verify_lll(b, res))
  // Determinant invariant: |det(B_red)| == |det(B)|
  assert_eq(@arith.abs_bi(@arith.det(res.basis)), @arith.abs_bi(@arith.det(b)))
  // Shortest vector norm squared drops dramatically (from [1,1,1] norm 3, [3,5,6] norm 70 -> [0,1,0] norm 1!)
  let n0 = @types.vec_norm_sq(res.basis.row(0))
  assert_eq(n0, 1N)

  // Skewed 4D lattice with unimodular scrambling
  let base4 = @types.IntMat::from_ints([
    [1, 0, 0, 0],
    [0, 2, 0, 0],
    [0, 0, 3, 0],
    [0, 0, 0, 5],
  ])
  let scramble = @types.IntMat::from_ints([
    [1, 3, 7, 11],
    [0, 1, 2, 5],
    [0, 0, 1, 3],
    [1, 4, 10, 20],
  ])
  assert_true(@arith.is_unimodular(scramble))
  let skewed = scramble.mul(base4)
  let r4 = lll_reduce(skewed, options=LllOptions::strict())
  assert_true(verify_lll(skewed, r4))
  assert_eq(@arith.abs_bi(@arith.det(r4.basis)), 30N)
  assert_eq(@types.vec_norm_sq(r4.basis.row(0)), 1N)
}

///|
test "LLL integer relation finder recovers minimal polynomial of sqrt(2)+sqrt(3)" {
  // alpha = sqrt(2) + sqrt(3) = 3.146264369941972342329135...
  // Minimal polynomial: x^4 - 10 x^2 + 1 = 0 (coefficients [1, 0, -10, 0, 1])
  // Scale powers [1, alpha, alpha^2, alpha^3, alpha^4] by 10^15
  let vals : Array[BigInt] = [
    1000000000000000N, // 1
     3146264369941972N, // alpha
     9898979485566356N, // alpha^2
     31144806253528454N, // alpha^3
     97989794855663562N, // alpha^4
  ]
  let rel = find_integer_relation(vals, 1N)
  assert_eq(rel, [1N, 0N, -10N, 0N, 1N])
}
