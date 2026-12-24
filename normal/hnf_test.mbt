///|
test "Row HNF canonical form and unimodular certificate" {
  let a = @types.IntMat::from_ints([[2, 4, 4], [-6, 6, 12], [10, -4, -16]])
  let res = hnf_row(a)
  assert_true(verify_hnf_row(a, res))
  assert_eq(res.rank, 3)
  assert_eq(res.pivots, [0, 1, 2])
  // Product of diagonal pivots equals |det(a)|
  let mut diag_prod = 1N
  for i = 0; i < 3; i = i + 1 {
    diag_prod = diag_prod * res.h.get(i, i)
  }
  assert_eq(diag_prod, @arith.abs_bi(@arith.det(a)))

  // Uniqueness: left-multiplying by any unimodular matrix gives identical Row HNF
  let w = @types.IntMat::from_ints([[1, 2, -1], [0, 1, 3], [2, 5, 2]])
  let res2 = hnf_row(w.mul(a))
  assert_true(verify_hnf_row(w.mul(a), res2))
  assert_eq(res2.h, res.h)
}

///|
test "Row and Column HNF on rank-deficient rectangular matrices" {
  let a = @types.IntMat::from_ints([
    [0, 2, 4, -6],
    [0, -3, -6, 9],
    [0, 4, 10, -8],
  ])
  let rr = hnf_row(a)
  assert_true(verify_hnf_row(a, rr))
  assert_eq(rr.rank, 2)
  assert_eq(rr.pivots, [1, 2])

  let rc = hnf_col(a)
  assert_true(verify_hnf_col(a, rc))
  assert_eq(rc.rank, 2)
  // Last two columns of rc.h must be zero; last two columns of rc.v are in ker(a)
  let zero_cols = rc.h.submatrix(0, 3, 2, 4)
  assert_true(zero_cols.is_zero())
  let ker_part = rc.v.submatrix(0, 4, 2, 4)
  assert_true(a.mul(ker_part).is_zero())
}
