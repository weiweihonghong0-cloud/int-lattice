///|
fn main {
  try {
    // Polyhedral compiler loop-dependence check:
    // Loop nest writes A[2*i1 + 3*j1 + 1] and reads A[4*i2 - j2 + 5]
    // Dependence exists iff 2*i1 + 3*j1 - 4*i2 + j2 = 4 has integer solutions.
    let a = @types.IntMat::from_ints([[2, 3, -4, 1]])
    let b = [4N]
    println("1. Affine loop dependence: 2*i1 + 3*j1 - 4*i2 + j2 = 4")
    match @diophantine.solve_diophantine(a, b) {
      Infeasible => println("   independent (no integer solution)")
      Feasible(x0, ker) => {
        let check = a.mul_vec(x0) == b
        let sample = @diophantine.eval_diophantine_solution(x0, ker, [
          1N,
          -2N,
          3N,
        ])
        let check_sample = a.mul_vec(sample) == b
        println(
          "   dependent! particular x0 valid = \{check}, nullity = \{ker.cols()}",
        )
        println("   parametric sample t=[1,-2,3] valid = \{check_sample}")
      }
    }

    // Parity-separated array accesses: A[2*i1 + 4*j1] vs A[2*i2 + 4*j2 + 1]
    // Dependence equation: 2*i1 + 4*j1 - 2*i2 - 4*j2 = 1 -> gcd=2 does not divide 1
    let a_even = @types.IntMat::from_ints([[2, 4, -2, -4]])
    let b_odd = [1N]
    let dep_even = @diophantine.solve_diophantine(a_even, b_odd)
    println("2. Parity-separated loop: 2*i1 + 4*j1 - 2*i2 - 4*j2 = 1")
    println("   infeasible (proven parallelizable) = \{dep_even == Infeasible}")

    // Unimodular loop skewing + interchange transform verification
    let u = @types.IntMat::from_ints([[1, 2, 0], [0, 1, 1], [1, 3, 2]])
    let u_inv = @arith.inv_unimodular(u)
    println("3. Unimodular loop transform verification")
    println(
      "   det(U) = \{@arith.det(u)}, U * U^-1 == I = \{u.mul(u_inv).is_identity()}",
    )
  } catch {
    err => println("error: \{err}")
  }
}
