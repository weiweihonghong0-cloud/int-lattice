///|
test "Exact linear Diophantine solver: feasible, parameterized, and infeasible" {
  // Underdetermined system: 2x + 4y + 6z = 10, 3x + 6y + 12z = 18
  // Solution exists: e.g. x + 2y = 2, z = 1 => x = 2 - 2t, y = t, z = 1
  let a = @types.IntMat::from_ints([[2, 4, 6], [3, 6, 12]])
  let b = [10N, 18N]
  match solve_diophantine(a, b) {
    Infeasible => fail("expected feasible system")
    Feasible(x0, ker) => {
      assert_eq(ker.rows(), 3)
      assert_eq(ker.cols(), 1)
      assert_eq(a.mul_vec(x0), b)
      assert_true(a.mul(ker).is_zero())
      for t in [-5N, -1N, 0N, 3N, 17N] {
        let xt = eval_diophantine_solution(x0, ker, [t])
        assert_eq(a.mul_vec(xt), b)
      }
    }
  }

  // Infeasible due to parity: 2x + 4y + 6z = 11
  let b_bad = [11N, 18N]
  assert_eq(solve_diophantine(a, b_bad), Infeasible)
}

///|
test "Integer kernel primitivity, lattice membership, equality, and index" {
  let a = @types.IntMat::from_ints([[1, 2, 3, 4], [2, 3, 4, 5]])
  let ker = int_kernel(a)
  assert_eq(ker.rows(), 4)
  assert_eq(ker.cols(), 2)
  assert_true(a.mul(ker).is_zero())
  // Kernel columns must be primitive (SNF invariant factors all 1)
  let sk = @normal.snf(ker)
  assert_eq(sk.invariant_factors, [1N, 1N])

  let super_lat = @types.IntMat::from_ints([[1, 0], [0, 1]])
  let sub_lat = @types.IntMat::from_ints([[2, 1], [0, 3]])
  assert_eq(sublattice_index(super_lat, sub_lat), 6N)

  let (in_sub, coords) = lattice_contains(sub_lat, [4N, 5N])
  assert_true(in_sub)
  assert_eq(sub_lat.mul_left_vec(coords), [4N, 5N])
  let (not_in, _) = lattice_contains(sub_lat, [1N, 0N])
  assert_false(not_in)

  // Unimodular change of basis yields equal lattice
  let u = @types.IntMat::from_ints([[1, 2], [1, 1]])
  assert_true(lattice_equal(sub_lat, u.mul(sub_lat)))
}
