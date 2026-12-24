///|
test "Smith Normal Form canonical invariants and certificates" {
  let a = @types.IntMat::from_ints([[2, 4, 4], [-6, 6, 12], [10, -4, -16]])
  let res = snf(a)
  assert_true(verify_snf(a, res))
  assert_eq(res.invariant_factors, [2N, 6N, 12N])
  assert_eq(res.rank, 3)

  // Rectangular rank-deficient matrix requiring divisibility adjustment
  let b = @types.IntMat::from_ints([[2, 0, 0, 0], [0, 3, 0, 0], [0, 0, 0, 5]])
  let res_b = snf(b)
  assert_true(verify_snf(b, res_b))
  assert_eq(res_b.invariant_factors, [1N, 1N, 30N])
}

///|
test "Simplicial homology of RP^2 and Klein bottle captures Z/2Z torsion" {
  // Minimal CW/cell complex for Real Projective Plane RP^2:
  // C_2 = Z, C_1 = Z, C_0 = Z; d_2 = [2], d_1 = [0]
  let d1_rp2 = @types.IntMat::from_ints([[0]])
  let d2_rp2 = @types.IntMat::from_ints([[2]])
  let h1_rp2 = homology_from_boundaries(d1_rp2, d2_rp2)
  assert_eq(h1_rp2.betti, 0)
  assert_eq(h1_rp2.torsion, [2N])
  assert_eq(Show::to_string(h1_rp2), "Z/2Z")

  // Minimal CW complex for Klein bottle:
  // C_2 = Z (1 face), C_1 = Z^2 (edges a, b), C_0 = Z (1 vertex)
  // d_1 = [0, 0], d_2 = [[2], [0]] (boundary of 2-cell is a + b + a - b = 2a)
  let d1_klein = @types.IntMat::from_ints([[0, 0]])
  let d2_klein = @types.IntMat::from_ints([[2], [0]])
  let h1_klein = homology_from_boundaries(d1_klein, d2_klein)
  assert_eq(h1_klein.betti, 1)
  assert_eq(h1_klein.torsion, [2N])
  assert_eq(Show::to_string(h1_klein), "Z (+) Z/2Z")

  // 2-Torus T^2: C_2 = Z, C_1 = Z^2, C_0 = Z; d_1 = [0, 0], d_2 = [[0], [0]]
  let d2_torus = @types.IntMat::from_ints([[0], [0]])
  let h1_torus = homology_from_boundaries(d1_klein, d2_torus)
  assert_eq(h1_torus.betti, 2)
  assert_eq(h1_torus.torsion, [])
  assert_eq(Show::to_string(h1_torus), "Z^2")
}
