///|
test "complete_primitive_row_unimodular matches row 0 and |det| == 1 on non-adjacent vectors" {
  let cases : Array[Array[BigInt]] = [
    [2N, 0N, 3N],
    [0N, 0N, 1N],
    [-1N, 0N, 0N],
    [6N, 10N, 15N],
    [-3N, 0N, 5N, 0N, -7N],
    [0N, -4N, 6N, 9N],
  ]
  for p in cases {
    let w = complete_primitive_row_unimodular(p)
    assert_eq(w.row(0), p)
    assert_true(@arith.is_unimodular(w))
  }
}
