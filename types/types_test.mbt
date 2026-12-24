///|
test "BigRat normalization, arithmetic, and rounding" {
  let a = BigRat::from_ints(-6, -9)
  assert_eq(a.num(), 2N)
  assert_eq(a.den(), 3N)
  assert_eq(Show::to_string(a), "2/3")

  let b = BigRat::from_ints(5, -10)
  assert_eq(b.num(), -1N)
  assert_eq(b.den(), 2N)
  assert_eq(Show::to_string(a + b), "1/6")
  assert_eq(Show::to_string(a - b), "7/6")
  assert_eq(Show::to_string(a * b), "-1/3")
  assert_eq(Show::to_string(a.div(b)), "-4/3")
  assert_eq(BigRat::zero().is_zero(), true)
  assert_eq(b.abs(), BigRat::from_ints(1, 2))

  // Rounding at exact half-integers and negative values
  assert_eq(BigRat::from_ints(1, 2).round_nearest(), 1N)
  assert_eq(BigRat::from_ints(-1, 2).round_nearest(), 0N)
  assert_eq(BigRat::from_ints(-3, 2).round_nearest(), -1N)
  assert_eq(BigRat::from_ints(-5, 3).round_nearest(), -2N)
  assert_eq(BigRat::from_ints(5, 3).round_nearest(), 2N)
  assert_eq(BigRat::from_ints(-5, 3).floor(), -2N)
  assert_eq(BigRat::from_ints(-5, 3).ceil(), -1N)
  assert_eq(BigRat::from_ints(4, 2).floor(), 2N)
  assert_eq(BigRat::from_ints(4, 2).ceil(), 2N)

  // Large BigInt rationals (> 64-bit)
  let big_n = 1000000000000000000000000000000N
  let big_r = BigRat::new(big_n * 3N, big_n * 4N)
  assert_eq(big_r, BigRat::from_ints(3, 4))
  assert_true((big_r.to_double_approx() - 0.75).abs() < 1.0e-15)
}

///|
test "BigRat division by zero raises" {
  try {
    let _ = BigRat::from_ints(1, 0)
  } catch {
    DivisionByZero(_) => ()
    _ => fail("expected DivisionByZero")
  } noraise {
    _ => fail("expected BigRat::from_ints(1, 0) to raise")
  }
  try {
    let _ = BigRat::one().div(BigRat::zero())
  } catch {
    DivisionByZero(_) => ()
    _ => fail("expected DivisionByZero")
  } noraise {
    _ => fail("expected BigRat::div by zero to raise")
  }
}

///|
test "IntMat operations and elementary transforms" {
  let a = IntMat::from_ints([[1, 2], [3, 4]])
  let b = IntMat::from_ints([[2, 0], [1, 2]])
  let c = a.mul(b)
  assert_eq(c, IntMat::from_ints([[4, 4], [10, 8]]))
  assert_eq(a.transpose(), IntMat::from_ints([[1, 3], [2, 4]]))
  assert_eq(a.mul_vec([5N, -1N]), [3N, 11N])
  assert_eq(a.mul_left_vec([2N, -1N]), [-1N, 0N])

  let g = a.gram_matrix()
  assert_eq(g, IntMat::from_ints([[5, 11], [11, 25]]))
  assert_eq(a.hadamard_bound_sq(), 125N)

  let m = a.clone()
  m.add_mul_row(1, 0, -3N)
  assert_eq(m, IntMat::from_ints([[1, 2], [0, -2]]))
  m.swap_rows(0, 1)
  m.neg_row(0)
  assert_eq(m, IntMat::from_ints([[0, 2], [1, 2]]))

  let id = IntMat::identity(3)
  assert_true(id.is_identity())
  assert_true(id.is_square())
  assert_eq(vec_dot([1N, 2N, 3N], [4N, -5N, 6N]), 12N)
  assert_eq(vec_norm_sq([3N, -4N]), 25N)

  // Verify error formatting
  assert_true(
    Show::to_string(invalid_parameter("x")).contains("InvalidParameter"),
  )
  assert_true(Show::to_string(singular_matrix("x")).contains("SingularMatrix"))
  assert_true(Show::to_string(empty_input("x")).contains("EmptyInput"))
  assert_true(
    Show::to_string(not_full_row_rank("x")).contains("NotFullRowRank"),
  )
  assert_true(Show::to_string(budget_exceeded("x")).contains("BudgetExceeded"))
}
