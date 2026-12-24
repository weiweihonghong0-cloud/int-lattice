///|
/// Return the absolute value `|x|` of a `BigInt`.
pub fn abs_bi(x : BigInt) -> BigInt {
  if x < 0N {
    -x
  } else {
    x
  }
}

///|
/// Return `-1`, `0`, or `1` according to the sign of `x`.
pub fn sign_bi(x : BigInt) -> Int {
  if x < 0N {
    -1
  } else if x > 0N {
    1
  } else {
    0
  }
}

///|
/// Exact greatest common divisor `gcd(|a|, |b|) >= 0`.
pub fn gcd(a : BigInt, b : BigInt) -> BigInt {
  let mut x = abs_bi(a)
  let mut y = abs_bi(b)
  while !y.is_zero() {
    let r = x % y
    x = y
    y = r
  }
  x
}

///|
/// Exact least common multiple `lcm(|a|, |b|) >= 0` (returns `0` if either input is `0`).
pub fn lcm(a : BigInt, b : BigInt) -> BigInt {
  if a.is_zero() || b.is_zero() {
    return 0N
  }
  let g = gcd(a, b)
  abs_bi(a / g) * abs_bi(b)
}

///|
/// Extended Euclidean algorithm returning `(g, x, y)` such that
/// `g = gcd(|a|, |b|) >= 0` and `a * x + b * y == g`.
pub fn ext_gcd(a : BigInt, b : BigInt) -> (BigInt, BigInt, BigInt) {
  let mut old_r = a
  let mut r = b
  let mut old_s = 1N
  let mut s = 0N
  let mut old_t = 0N
  let mut t = 1N
  while !r.is_zero() {
    let q = old_r / r
    let next_r = old_r - q * r
    old_r = r
    r = next_r
    let next_s = old_s - q * s
    old_s = s
    s = next_s
    let next_t = old_t - q * t
    old_t = t
    t = next_t
  }
  if old_r < 0N {
    (-old_r, -old_s, -old_t)
  } else {
    (old_r, old_s, old_t)
  }
}

///|
/// Euclidean division returning `(q, r)` such that `a = q * b + r` and
/// `0 <= r < |b|`. Raises `DivisionByZero` when `b == 0`.
pub fn div_rem_euclid(
  a : BigInt,
  b : BigInt,
) -> (BigInt, BigInt) raise @types.LatticeError {
  if b.is_zero() {
    raise @types.DivisionByZero("div_rem_euclid: division by zero")
  }
  let mut q = a / b
  let mut r = a % b
  if r < 0N {
    if b > 0N {
      q = q - 1N
      r = r + b
    } else {
      q = q + 1N
      r = r - b
    }
  }
  (q, r)
}

///|
/// Floor division returning `(q, r)` with `q = floor(a / b)` and `a = q * b + r`.
/// Raises `DivisionByZero` when `b == 0`.
pub fn div_rem_floor(
  a : BigInt,
  b : BigInt,
) -> (BigInt, BigInt) raise @types.LatticeError {
  if b.is_zero() {
    raise @types.DivisionByZero("div_rem_floor: division by zero")
  }
  let mut q = a / b
  let mut r = a % b
  if !r.is_zero() && (r < 0N) != (b < 0N) {
    q = q - 1N
    r = r + b
  }
  (q, r)
}

///|
/// Exact nearest-integer quotient `floor(a / b + 1/2)`.
/// Guarantees `|a/b - q| <= 1/2`. Raises `DivisionByZero` when `b == 0`.
pub fn round_div_nearest(
  a : BigInt,
  b : BigInt,
) -> BigInt raise @types.LatticeError {
  if b.is_zero() {
    raise @types.DivisionByZero("round_div_nearest: division by zero")
  }
  let (num, den) = if b < 0N { (-a, -b) } else { (a, b) }
  let (q, _) = div_rem_floor(num * 2N + den, den * 2N)
  q
}

///|
/// Exact integer square root `floor(sqrt(n))` for `n >= 0` via Newton's method.
/// Raises `InvalidParameter` if `n < 0`.
pub fn isqrt(n : BigInt) -> BigInt raise @types.LatticeError {
  if n < 0N {
    raise @types.InvalidParameter("isqrt: negative argument")
  }
  if n <= 1N {
    return n
  }
  // Initial upper estimate: 2^ceil(bit_length / 2)
  let shift = (n.bit_length() + 1) / 2
  let mut x = 1N << shift
  while true {
    let next = (x + n / x) >> 1
    if next >= x {
      return x
    }
    x = next
  }
  x
}

///|
/// Greatest common divisor of all entries in an integer vector (`>= 0`).
pub fn vec_gcd(v : Array[BigInt]) -> BigInt {
  let mut g = 0N
  for x in v {
    g = gcd(g, x)
    if g == 1N {
      return 1N
    }
  }
  g
}

///|
/// Return the primitive part of an integer vector (dividing by `vec_gcd(v)`).
/// Returns an all-zero copy if `v` is the zero vector.
pub fn primitive_part(v : Array[BigInt]) -> Array[BigInt] {
  let g = vec_gcd(v)
  if g <= 1N {
    return v.copy()
  }
  let out = Array::make(v.length(), 0N)
  for i = 0; i < v.length(); i = i + 1 {
    out[i] = v[i] / g
  }
  out
}
