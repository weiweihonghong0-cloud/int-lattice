///|
fn main {
  try {
    // 1. CJLOSS lattice attack on a subset-sum (Merkle-Hellman knapsack) instance
    let weights : Array[BigInt] = [
      1031N, 1453N, 1987N, 2311N, 2749N, 3167N, 4099N, 5113N,
    ]
    let secret : Array[Int] = [1, 0, 1, 1, 0, 1, 0, 1]
    let n = weights.length()
    let mut target_sum = 0N
    for i = 0; i < n; i = i + 1 {
      if secret[i] == 1 {
        target_sum = target_sum + weights[i]
      }
    }

    // Build (n+1) x (n+1) CJLOSS balanced lattice with scale N = 10
    let scale = 10N
    let rows : Array[Array[BigInt]] = Array(capacity=n + 1)
    for i = 0; i < n; i = i + 1 {
      let r = Array::make(n + 1, 0N)
      r[i] = 2N
      r[n] = scale * weights[i]
      rows.push(r)
    }
    let last = Array::make(n + 1, 1N)
    last[n] = scale * target_sum
    rows.push(last)
    let lat = @types.IntMat::from_rows(rows)

    let lll_res = @lll.lll_reduce(lat, options=@lll.LllOptions::strict())
    let bkz_res = @bkz.bkz_reduce(lat, options=@bkz.BkzOptions::new(6))

    let mut recovered : Array[Int] = []
    for i = 0; i < bkz_res.basis.rows(); i = i + 1 {
      let row = bkz_res.basis.row(i)
      if !row[n].is_zero() {
        continue
      }
      let mut all_pm1 = true
      for j = 0; j < n; j = j + 1 {
        if row[j] != 1N && row[j] != -1N {
          all_pm1 = false
          break
        }
      }
      if all_pm1 {
        // Test both sign orientations (+1 -> bit 0 or bit 1)
        let cand_pos = Array::make(n, 0)
        let cand_neg = Array::make(n, 0)
        let mut sum_pos = 0N
        let mut sum_neg = 0N
        for j = 0; j < n; j = j + 1 {
          if row[j] == 1N {
            cand_pos[j] = 1
            sum_pos = sum_pos + weights[j]
          } else {
            cand_neg[j] = 1
            sum_neg = sum_neg + weights[j]
          }
        }
        if sum_pos == target_sum {
          recovered = cand_pos
          break
        }
        if sum_neg == target_sum {
          recovered = cand_neg
          break
        }
      }
    }

    println("1. Subset-sum (knapsack) lattice attack (n=\{n}, S=\{target_sum})")
    println(
      "   LLL verified = \{@lll.verify_lll(lat, lll_res)}, swaps = \{lll_res.swaps}",
    )
    println(
      "   BKZ-6 tours = \{bkz_res.tours}, insertions = \{bkz_res.insertions}, nodes = \{bkz_res.nodes_visited}",
    )
    println("   exact message match = \{recovered == secret}")

    // 2. Noisy lattice decoding (Babai nearest-plane vs exact Schnorr-Euchner CVP)
    let code_basis = @types.IntMat::from_ints([
      [12, 3, -2, 1],
      [1, 11, 3, -2],
      [-2, 1, 13, 2],
      [2, -3, 1, 11],
    ])
    let tx_coords = [2N, -3N, 1N, 4N]
    let codeword = code_basis.mul_left_vec(tx_coords)
    let noise = [2N, -1N, 3N, -2N]
    let received = @types.vec_add(codeword, noise)
    let babai = @bkz.cvp_babai(code_basis, received)
    let exact = @bkz.cvp_exact(code_basis, received)
    println(
      "2. 4D noisy lattice decoding (||noise||^2 = \{@types.vec_norm_sq(noise)})",
    )
    println(
      "   Babai dist_sq = \{babai.dist_sq}, recovered = \{babai.coords == tx_coords}",
    )
    println(
      "   Exact CVP dist_sq = \{exact.dist_sq}, nodes = \{exact.nodes_visited}, recovered = \{exact.coords == tx_coords}",
    )
  } catch {
    err => println("error: \{err}")
  }
}
