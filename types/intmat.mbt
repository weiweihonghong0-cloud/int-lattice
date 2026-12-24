///|
/// Exact dense row-major arbitrary-precision integer matrix over `BigInt`.
/// Rows are indexed `0 <= i < rows`, columns `0 <= j < cols`.
pub struct IntMat {
  priv rows : Int
  priv cols : Int
  priv data : Array[BigInt]
} derive(Eq, Debug)

///|
/// Create an `rows x cols` zero matrix.
/// Raises `LatticeError::InvalidDimension` if `rows < 0` or `cols < 0`.
pub fn IntMat::zeros(rows : Int, cols : Int) -> IntMat raise LatticeError {
  if rows < 0 || cols < 0 {
    raise InvalidDimension("IntMat::zeros: negative dimension")
  }
  { rows, cols, data: Array::make(rows * cols, 0N), }
}

///|
/// Create an `n x n` integer identity matrix.
/// Raises `LatticeError::InvalidDimension` if `n < 0`.
pub fn IntMat::identity(n : Int) -> IntMat raise LatticeError {
  if n < 0 {
    raise InvalidDimension("IntMat::identity: negative dimension")
  }
  let data = Array::make(n * n, 0N)
  for i = 0; i < n; i = i + 1 {
    data[i * n + i] = 1N
  }
  { rows: n, cols: n, data, }
}

///|
/// Create an `IntMat` from a ragged-checked array of `BigInt` rows.
pub fn IntMat::from_rows(
  rows_arr : Array[Array[BigInt]],
) -> IntMat raise LatticeError {
  let m = rows_arr.length()
  if m == 0 {
    return { rows: 0, cols: 0, data: [], }
  }
  let n = rows_arr[0].length()
  let data = Array::make(m * n, 0N)
  for i = 0; i < m; i = i + 1 {
    if rows_arr[i].length() != n {
      raise DimensionMismatch(
        "IntMat::from_rows: inconsistent row length at row \{i}",
      )
    }
    for j = 0; j < n; j = j + 1 {
      data[i * n + j] = rows_arr[i][j]
    }
  }
  { rows: m, cols: n, data, }
}

///|
/// Create an `IntMat` from a 2D array of `Int`.
pub fn IntMat::from_ints(
  rows_arr : Array[Array[Int]],
) -> IntMat raise LatticeError {
  let m = rows_arr.length()
  if m == 0 {
    return { rows: 0, cols: 0, data: [], }
  }
  let n = rows_arr[0].length()
  let data = Array::make(m * n, 0N)
  for i = 0; i < m; i = i + 1 {
    if rows_arr[i].length() != n {
      raise DimensionMismatch(
        "IntMat::from_ints: inconsistent row length at row \{i}",
      )
    }
    for j = 0; j < n; j = j + 1 {
      data[i * n + j] = BigInt::from_int(rows_arr[i][j])
    }
  }
  { rows: m, cols: n, data, }
}

///|
/// Create an `IntMat` from a 2D array of `Int64`.
pub fn IntMat::from_int64s(
  rows_arr : Array[Array[Int64]],
) -> IntMat raise LatticeError {
  let m = rows_arr.length()
  if m == 0 {
    return { rows: 0, cols: 0, data: [], }
  }
  let n = rows_arr[0].length()
  let data = Array::make(m * n, 0N)
  for i = 0; i < m; i = i + 1 {
    if rows_arr[i].length() != n {
      raise DimensionMismatch(
        "IntMat::from_int64s: inconsistent row length at row \{i}",
      )
    }
    for j = 0; j < n; j = j + 1 {
      data[i * n + j] = BigInt::from_int64(rows_arr[i][j])
    }
  }
  { rows: m, cols: n, data, }
}

///|
/// Create an `IntMat` from explicit shape and flat row-major data.
pub fn IntMat::from_flat(
  rows : Int,
  cols : Int,
  data : Array[BigInt],
) -> IntMat raise LatticeError {
  if rows < 0 || cols < 0 {
    raise InvalidDimension("IntMat::from_flat: negative dimension")
  }
  if data.length() != rows * cols {
    raise DimensionMismatch(
      "IntMat::from_flat: expected \{rows * cols} entries, got \{data.length()}",
    )
  }
  { rows, cols, data: data.copy(), }
}

///|
/// Return a deep copy of this matrix.
pub fn IntMat::clone(self : IntMat) -> IntMat {
  { rows: self.rows, cols: self.cols, data: self.data.copy(), }
}

///|
/// Number of rows.
pub fn IntMat::rows(self : IntMat) -> Int {
  self.rows
}

///|
/// Number of columns.
pub fn IntMat::cols(self : IntMat) -> Int {
  self.cols
}

///|
/// Return `true` iff `rows == cols`.
pub fn IntMat::is_square(self : IntMat) -> Bool {
  self.rows == self.cols
}

///|
/// Return `true` iff all entries are zero.
pub fn IntMat::is_zero(self : IntMat) -> Bool {
  for v in self.data {
    if !v.is_zero() {
      return false
    }
  }
  true
}

///|
/// Return `true` iff the matrix is square and equals the identity matrix.
pub fn IntMat::is_identity(self : IntMat) -> Bool {
  if self.rows != self.cols {
    return false
  }
  let n = self.rows
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let expected = if i == j { 1N } else { 0N }
      if self.data[i * n + j] != expected {
        return false
      }
    }
  }
  true
}

///|
/// Read entry `(r, c)`. Raises `IndexOutOfBounds` if invalid.
pub fn IntMat::get(
  self : IntMat,
  r : Int,
  c : Int,
) -> BigInt raise LatticeError {
  if r < 0 || r >= self.rows || c < 0 || c >= self.cols {
    raise IndexOutOfBounds(
      "IntMat::get: (\{r}, \{c}) out of bounds for \{self.rows}x\{self.cols}",
    )
  }
  self.data[r * self.cols + c]
}

///|
/// Write entry `(r, c)`. Raises `IndexOutOfBounds` if invalid.
pub fn IntMat::set(
  self : IntMat,
  r : Int,
  c : Int,
  val : BigInt,
) -> Unit raise LatticeError {
  if r < 0 || r >= self.rows || c < 0 || c >= self.cols {
    raise IndexOutOfBounds(
      "IntMat::set: (\{r}, \{c}) out of bounds for \{self.rows}x\{self.cols}",
    )
  }
  self.data[r * self.cols + c] = val
}

///|
/// Extract a copy of row `r`.
pub fn IntMat::row(self : IntMat, r : Int) -> Array[BigInt] raise LatticeError {
  if r < 0 || r >= self.rows {
    raise IndexOutOfBounds("IntMat::row: row \{r} out of bounds")
  }
  let out = Array::make(self.cols, 0N)
  let base = r * self.cols
  for j = 0; j < self.cols; j = j + 1 {
    out[j] = self.data[base + j]
  }
  out
}

///|
/// Extract a copy of column `c`.
pub fn IntMat::col(self : IntMat, c : Int) -> Array[BigInt] raise LatticeError {
  if c < 0 || c >= self.cols {
    raise IndexOutOfBounds("IntMat::col: col \{c} out of bounds")
  }
  let out = Array::make(self.rows, 0N)
  for i = 0; i < self.rows; i = i + 1 {
    out[i] = self.data[i * self.cols + c]
  }
  out
}

///|
/// Convert matrix to an array of row copies.
pub fn IntMat::to_rows(self : IntMat) -> Array[Array[BigInt]] {
  let out : Array[Array[BigInt]] = Array(capacity=self.rows)
  for i = 0; i < self.rows; i = i + 1 {
    let r = Array::make(self.cols, 0N)
    let base = i * self.cols
    for j = 0; j < self.cols; j = j + 1 {
      r[j] = self.data[base + j]
    }
    out.push(r)
  }
  out
}

///|
/// Swap rows `r1` and `r2` in place (elementary unimodular row op).
pub fn IntMat::swap_rows(
  self : IntMat,
  r1 : Int,
  r2 : Int,
) -> Unit raise LatticeError {
  if r1 < 0 || r1 >= self.rows || r2 < 0 || r2 >= self.rows {
    raise IndexOutOfBounds("IntMat::swap_rows: index out of bounds")
  }
  if r1 == r2 {
    return
  }
  let b1 = r1 * self.cols
  let b2 = r2 * self.cols
  for j = 0; j < self.cols; j = j + 1 {
    let tmp = self.data[b1 + j]
    self.data[b1 + j] = self.data[b2 + j]
    self.data[b2 + j] = tmp
  }
}

///|
/// Swap columns `c1` and `c2` in place (elementary unimodular column op).
pub fn IntMat::swap_cols(
  self : IntMat,
  c1 : Int,
  c2 : Int,
) -> Unit raise LatticeError {
  if c1 < 0 || c1 >= self.cols || c2 < 0 || c2 >= self.cols {
    raise IndexOutOfBounds("IntMat::swap_cols: index out of bounds")
  }
  if c1 == c2 {
    return
  }
  for i = 0; i < self.rows; i = i + 1 {
    let base = i * self.cols
    let tmp = self.data[base + c1]
    self.data[base + c1] = self.data[base + c2]
    self.data[base + c2] = tmp
  }
}

///|
/// Negate row `r` in place (`row[r] *= -1`).
pub fn IntMat::neg_row(self : IntMat, r : Int) -> Unit raise LatticeError {
  if r < 0 || r >= self.rows {
    raise IndexOutOfBounds("IntMat::neg_row: index out of bounds")
  }
  let base = r * self.cols
  for j = 0; j < self.cols; j = j + 1 {
    self.data[base + j] = -self.data[base + j]
  }
}

///|
/// Negate column `c` in place (`col[c] *= -1`).
pub fn IntMat::neg_col(self : IntMat, c : Int) -> Unit raise LatticeError {
  if c < 0 || c >= self.cols {
    raise IndexOutOfBounds("IntMat::neg_col: index out of bounds")
  }
  for i = 0; i < self.rows; i = i + 1 {
    let idx = i * self.cols + c
    self.data[idx] = -self.data[idx]
  }
}

///|
/// In-place elementary row operation: `row[dst] += factor * row[src]`.
pub fn IntMat::add_mul_row(
  self : IntMat,
  dst : Int,
  src : Int,
  factor : BigInt,
) -> Unit raise LatticeError {
  if dst < 0 || dst >= self.rows || src < 0 || src >= self.rows {
    raise IndexOutOfBounds("IntMat::add_mul_row: index out of bounds")
  }
  if factor.is_zero() {
    return
  }
  let bd = dst * self.cols
  let bs = src * self.cols
  for j = 0; j < self.cols; j = j + 1 {
    self.data[bd + j] = self.data[bd + j] + factor * self.data[bs + j]
  }
}

///|
/// In-place elementary column operation: `col[dst] += factor * col[src]`.
pub fn IntMat::add_mul_col(
  self : IntMat,
  dst : Int,
  src : Int,
  factor : BigInt,
) -> Unit raise LatticeError {
  if dst < 0 || dst >= self.cols || src < 0 || src >= self.cols {
    raise IndexOutOfBounds("IntMat::add_mul_col: index out of bounds")
  }
  if factor.is_zero() {
    return
  }
  for i = 0; i < self.rows; i = i + 1 {
    let base = i * self.cols
    self.data[base + dst] = self.data[base + dst] +
      factor * self.data[base + src]
  }
}

///|
/// Return the transpose `A^T`.
pub fn IntMat::transpose(self : IntMat) -> IntMat {
  let out = Array::make(self.rows * self.cols, 0N)
  for i = 0; i < self.rows; i = i + 1 {
    for j = 0; j < self.cols; j = j + 1 {
      out[j * self.rows + i] = self.data[i * self.cols + j]
    }
  }
  { rows: self.cols, cols: self.rows, data: out, }
}

///|
/// Exact matrix addition `self + other`.
pub fn IntMat::add(self : IntMat, other : IntMat) -> IntMat raise LatticeError {
  if self.rows != other.rows || self.cols != other.cols {
    raise DimensionMismatch("IntMat::add: shape mismatch")
  }
  let n = self.data.length()
  let out = Array::make(n, 0N)
  for i = 0; i < n; i = i + 1 {
    out[i] = self.data[i] + other.data[i]
  }
  { rows: self.rows, cols: self.cols, data: out, }
}

///|
/// Exact matrix subtraction `self - other`.
pub fn IntMat::sub(self : IntMat, other : IntMat) -> IntMat raise LatticeError {
  if self.rows != other.rows || self.cols != other.cols {
    raise DimensionMismatch("IntMat::sub: shape mismatch")
  }
  let n = self.data.length()
  let out = Array::make(n, 0N)
  for i = 0; i < n; i = i + 1 {
    out[i] = self.data[i] - other.data[i]
  }
  { rows: self.rows, cols: self.cols, data: out, }
}

///|
/// Exact negation `-self`.
pub fn IntMat::neg(self : IntMat) -> IntMat {
  let n = self.data.length()
  let out = Array::make(n, 0N)
  for i = 0; i < n; i = i + 1 {
    out[i] = -self.data[i]
  }
  { rows: self.rows, cols: self.cols, data: out, }
}

///|
/// Exact scalar multiplication `k * self`.
pub fn IntMat::scale(self : IntMat, k : BigInt) -> IntMat {
  let n = self.data.length()
  let out = Array::make(n, 0N)
  for i = 0; i < n; i = i + 1 {
    out[i] = k * self.data[i]
  }
  { rows: self.rows, cols: self.cols, data: out, }
}

///|
/// Exact matrix multiplication `self * other`.
pub fn IntMat::mul(self : IntMat, other : IntMat) -> IntMat raise LatticeError {
  if self.cols != other.rows {
    raise DimensionMismatch(
      "IntMat::mul: cannot multiply \{self.rows}x\{self.cols} by \{other.rows}x\{other.cols}",
    )
  }
  let m = self.rows
  let k = self.cols
  let n = other.cols
  let out = Array::make(m * n, 0N)
  for i = 0; i < m; i = i + 1 {
    let bi = i * k
    let oi = i * n
    for p = 0; p < k; p = p + 1 {
      let aip = self.data[bi + p]
      if !aip.is_zero() {
        let bp = p * n
        for j = 0; j < n; j = j + 1 {
          out[oi + j] = out[oi + j] + aip * other.data[bp + j]
        }
      }
    }
  }
  { rows: m, cols: n, data: out, }
}

///|
/// Exact matrix-vector product `A * v` (column vector `v` of length `cols`).
pub fn IntMat::mul_vec(
  self : IntMat,
  v : Array[BigInt],
) -> Array[BigInt] raise LatticeError {
  if v.length() != self.cols {
    raise DimensionMismatch(
      "IntMat::mul_vec: expected vector of length \{self.cols}, got \{v.length()}",
    )
  }
  let out = Array::make(self.rows, 0N)
  for i = 0; i < self.rows; i = i + 1 {
    let base = i * self.cols
    let mut acc = 0N
    for j = 0; j < self.cols; j = j + 1 {
      acc = acc + self.data[base + j] * v[j]
    }
    out[i] = acc
  }
  out
}

///|
/// Exact row-vector-matrix product `v^T * A` (row vector `v` of length `rows`).
/// Standard convention for integer combinations of row-basis lattice vectors.
pub fn IntMat::mul_left_vec(
  self : IntMat,
  v : Array[BigInt],
) -> Array[BigInt] raise LatticeError {
  if v.length() != self.rows {
    raise DimensionMismatch(
      "IntMat::mul_left_vec: expected vector of length \{self.rows}, got \{v.length()}",
    )
  }
  let out = Array::make(self.cols, 0N)
  for i = 0; i < self.rows; i = i + 1 {
    let vi = v[i]
    if !vi.is_zero() {
      let base = i * self.cols
      for j = 0; j < self.cols; j = j + 1 {
        out[j] = out[j] + vi * self.data[base + j]
      }
    }
  }
  out
}

///|
/// Extract submatrix covering rows `[r0, r1)` and columns `[c0, c1)`.
pub fn IntMat::submatrix(
  self : IntMat,
  r0 : Int,
  r1 : Int,
  c0 : Int,
  c1 : Int,
) -> IntMat raise LatticeError {
  if r0 < 0 || r1 < r0 || r1 > self.rows || c0 < 0 || c1 < c0 || c1 > self.cols {
    raise IndexOutOfBounds("IntMat::submatrix: invalid slice bounds")
  }
  let nr = r1 - r0
  let nc = c1 - c0
  let out = Array::make(nr * nc, 0N)
  for i = 0; i < nr; i = i + 1 {
    for j = 0; j < nc; j = j + 1 {
      out[i * nc + j] = self.data[(r0 + i) * self.cols + (c0 + j)]
    }
  }
  { rows: nr, cols: nc, data: out, }
}

///|
/// Vertically stack `self` above `other` (must share column count).
pub fn IntMat::vstack(
  self : IntMat,
  other : IntMat,
) -> IntMat raise LatticeError {
  if self.cols != other.cols {
    raise DimensionMismatch("IntMat::vstack: column count mismatch")
  }
  let nr = self.rows + other.rows
  let nc = self.cols
  let out = Array::make(nr * nc, 0N)
  for i = 0; i < self.data.length(); i = i + 1 {
    out[i] = self.data[i]
  }
  let off = self.data.length()
  for i = 0; i < other.data.length(); i = i + 1 {
    out[off + i] = other.data[i]
  }
  { rows: nr, cols: nc, data: out, }
}

///|
/// Horizontally concatenate `self` to the left of `other` (must share row count).
pub fn IntMat::hstack(
  self : IntMat,
  other : IntMat,
) -> IntMat raise LatticeError {
  if self.rows != other.rows {
    raise DimensionMismatch("IntMat::hstack: row count mismatch")
  }
  let nr = self.rows
  let nc = self.cols + other.cols
  let out = Array::make(nr * nc, 0N)
  for i = 0; i < nr; i = i + 1 {
    for j = 0; j < self.cols; j = j + 1 {
      out[i * nc + j] = self.data[i * self.cols + j]
    }
    for j = 0; j < other.cols; j = j + 1 {
      out[i * nc + self.cols + j] = other.data[i * other.cols + j]
    }
  }
  { rows: nr, cols: nc, data: out, }
}

///|
/// Compute the exact row Gram matrix `G = self * self^T` (`rows x rows`).
pub fn IntMat::gram_matrix(self : IntMat) -> IntMat {
  let m = self.rows
  let n = self.cols
  let out = Array::make(m * m, 0N)
  for i = 0; i < m; i = i + 1 {
    let bi = i * n
    for j = i; j < m; j = j + 1 {
      let bj = j * n
      let mut acc = 0N
      for k = 0; k < n; k = k + 1 {
        acc = acc + self.data[bi + k] * self.data[bj + k]
      }
      out[i * m + j] = acc
      out[j * m + i] = acc
    }
  }
  { rows: m, cols: m, data: out, }
}

///|
/// Exact squared Hadamard bound `prod_i ||row_i||^2 >= det(B B^T)`.
pub fn IntMat::hadamard_bound_sq(self : IntMat) -> BigInt {
  let mut prod = 1N
  for i = 0; i < self.rows; i = i + 1 {
    let base = i * self.cols
    let mut nsq = 0N
    for j = 0; j < self.cols; j = j + 1 {
      let v = self.data[base + j]
      nsq = nsq + v * v
    }
    prod = prod * nsq
  }
  prod
}

///|
/// Exact dot product of two integer vectors.
pub fn vec_dot(
  a : Array[BigInt],
  b : Array[BigInt],
) -> BigInt raise LatticeError {
  if a.length() != b.length() {
    raise DimensionMismatch("vec_dot: vector length mismatch")
  }
  let mut acc = 0N
  for i = 0; i < a.length(); i = i + 1 {
    acc = acc + a[i] * b[i]
  }
  acc
}

///|
/// Exact squared Euclidean norm `||v||^2 = sum_i v[i]^2`.
pub fn vec_norm_sq(v : Array[BigInt]) -> BigInt {
  let mut acc = 0N
  for x in v {
    acc = acc + x * x
  }
  acc
}

///|
/// Exact vector addition `a + b`.
pub fn vec_add(
  a : Array[BigInt],
  b : Array[BigInt],
) -> Array[BigInt] raise LatticeError {
  if a.length() != b.length() {
    raise DimensionMismatch("vec_add: vector length mismatch")
  }
  let out = Array::make(a.length(), 0N)
  for i = 0; i < a.length(); i = i + 1 {
    out[i] = a[i] + b[i]
  }
  out
}

///|
/// Exact vector subtraction `a - b`.
pub fn vec_sub(
  a : Array[BigInt],
  b : Array[BigInt],
) -> Array[BigInt] raise LatticeError {
  if a.length() != b.length() {
    raise DimensionMismatch("vec_sub: vector length mismatch")
  }
  let out = Array::make(a.length(), 0N)
  for i = 0; i < a.length(); i = i + 1 {
    out[i] = a[i] - b[i]
  }
  out
}

///|
/// Exact scalar-vector multiplication `k * v`.
pub fn vec_scale(k : BigInt, v : Array[BigInt]) -> Array[BigInt] {
  let out = Array::make(v.length(), 0N)
  for i = 0; i < v.length(); i = i + 1 {
    out[i] = k * v[i]
  }
  out
}

///|
/// Return `true` iff every entry of `v` is zero.
pub fn vec_is_zero(v : Array[BigInt]) -> Bool {
  for x in v {
    if !x.is_zero() {
      return false
    }
  }
  true
}

///|
/// Pretty-print matrix rows for debugging and examples.
pub impl Show for IntMat with fn output(self : IntMat, logger : &Logger) -> Unit {
  logger.write_char('[')
  for i = 0; i < self.rows; i = i + 1 {
    if i > 0 {
      logger.write_string(", ")
    }
    logger.write_char('[')
    let base = i * self.cols
    for j = 0; j < self.cols; j = j + 1 {
      if j > 0 {
        logger.write_string(", ")
      }
      logger.write_string(self.data[base + j].to_string())
    }
    logger.write_char(']')
  }
  logger.write_char(']')
}
