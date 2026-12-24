///|
fn main {
  try {
    // 1. Tetrahedron surface S^2: 4 vertices, 6 edges, 4 triangles
    let s2_edges : Array[(Int, Int)] = [
      (0, 1),
      (0, 2),
      (0, 3),
      (1, 2),
      (1, 3),
      (2, 3),
    ]
    let s2_eidx = Array::make(16, -1)
    for e = 0; e < 6; e = e + 1 {
      let (u, v) = s2_edges[e]
      s2_eidx[u * 4 + v] = e
    }
    let s2_tris : Array[(Int, Int, Int)] = [
      (0, 1, 2),
      (0, 1, 3),
      (0, 2, 3),
      (1, 2, 3),
    ]
    let d0_s2 = @types.IntMat::zeros(0, 4)
    let d1_s2 = @types.IntMat::zeros(4, 6)
    for e = 0; e < 6; e = e + 1 {
      let (u, v) = s2_edges[e]
      d1_s2.set(u, e, -1N)
      d1_s2.set(v, e, 1N)
    }
    let d2_s2 = @types.IntMat::zeros(6, 4)
    for t = 0; t < 4; t = t + 1 {
      let (a, b, c) = s2_tris[t]
      d2_s2.set(s2_eidx[b * 4 + c], t, 1N)
      d2_s2.set(s2_eidx[a * 4 + c], t, -1N)
      d2_s2.set(s2_eidx[a * 4 + b], t, 1N)
    }
    let d3_s2 = @types.IntMat::zeros(4, 0)
    let s2_h0 = @normal.homology_from_boundaries(d0_s2, d1_s2)
    let s2_h1 = @normal.homology_from_boundaries(d1_s2, d2_s2)
    let s2_h2 = @normal.homology_from_boundaries(d2_s2, d3_s2)
    let chi_s2 = s2_h0.betti - s2_h1.betti + s2_h2.betti
    println(
      "S^2 (4V, 6E, 4F): H0=\{s2_h0}, H1=\{s2_h1}, H2=\{s2_h2}, chi=\{chi_s2}",
    )

    // 2. Minimal 6-vertex triangulated RP^2 (hemi-icosahedron: 6V, 15E, 10F)
    let rp_edges : Array[(Int, Int)] = []
    let rp_eidx = Array::make(36, -1)
    for i = 0; i < 6; i = i + 1 {
      for j = i + 1; j < 6; j = j + 1 {
        rp_eidx[i * 6 + j] = rp_edges.length()
        rp_edges.push((i, j))
      }
    }
    let rp_tris : Array[(Int, Int, Int)] = [
      (0, 1, 2),
      (0, 1, 3),
      (0, 2, 4),
      (0, 3, 5),
      (0, 4, 5),
      (1, 2, 5),
      (1, 3, 4),
      (1, 4, 5),
      (2, 3, 4),
      (2, 3, 5),
    ]
    let d0_rp = @types.IntMat::zeros(0, 6)
    let d1_rp = @types.IntMat::zeros(6, 15)
    for e = 0; e < 15; e = e + 1 {
      let (u, v) = rp_edges[e]
      d1_rp.set(u, e, -1N)
      d1_rp.set(v, e, 1N)
    }
    let d2_rp = @types.IntMat::zeros(15, 10)
    for t = 0; t < 10; t = t + 1 {
      let (a, b, c) = rp_tris[t]
      d2_rp.set(rp_eidx[b * 6 + c], t, 1N)
      d2_rp.set(rp_eidx[a * 6 + c], t, -1N)
      d2_rp.set(rp_eidx[a * 6 + b], t, 1N)
    }
    let d3_rp = @types.IntMat::zeros(10, 0)
    let rp_h0 = @normal.homology_from_boundaries(d0_rp, d1_rp)
    let rp_h1 = @normal.homology_from_boundaries(d1_rp, d2_rp)
    let rp_h2 = @normal.homology_from_boundaries(d2_rp, d3_rp)
    let chi_rp = rp_h0.betti - rp_h1.betti + rp_h2.betti
    println(
      "RP^2 (6V, 15E, 10F): H0=\{rp_h0}, H1=\{rp_h1}, H2=\{rp_h2}, chi=\{chi_rp}",
    )

    // 3. Klein bottle CW complex: 1V, 2E, 1F
    let d0_k = @types.IntMat::zeros(0, 1)
    let d1_k = @types.IntMat::from_ints([[0, 0]])
    let d2_k = @types.IntMat::from_ints([[2], [0]])
    let d3_k = @types.IntMat::zeros(1, 0)
    let k_h0 = @normal.homology_from_boundaries(d0_k, d1_k)
    let k_h1 = @normal.homology_from_boundaries(d1_k, d2_k)
    let k_h2 = @normal.homology_from_boundaries(d2_k, d3_k)
    let chi_k = k_h0.betti - k_h1.betti + k_h2.betti
    println(
      "Klein bottle (1V, 2E, 1F): H0=\{k_h0}, H1=\{k_h1}, H2=\{k_h2}, chi=\{chi_k}",
    )
  } catch {
    err => println("error: \{err}")
  }
}
