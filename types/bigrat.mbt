///|
fn abs_bi(x : BigInt) -> BigInt {
  if x < 0N {
    -x
  } else {
    x
  }
}

///|
fn gcd_bi(a : BigInt, b : BigInt) -> BigInt {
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
/// Exact arbitrary-precision rational number `num / den` kept in lowest terms
/// with strictly positive denominator (`den > 0`, `gcd(|num|, den) == 1`).
pub struct BigRat {
  priv num : BigInt
  priv den : BigInt
} derive(Eq, Debug)

///|
/// Construct a normalized exact rational `num / den`.
/// Raises `LatticeError::DivisionByZero` if `den == 0`.
pub fn BigRat::new(num : BigInt, den : BigInt) -> BigRat raise LatticeError {
  if den.is_zero() {
    raise DivisionByZero("BigRat::new: zero denominator")
  }
  if num.is_zero() {
    return { num: 0N, den: 1N, }
  }
  let (n, d) = if den < 0N { (-num, -den) } else { (num, den) }
  let g = gcd_bi(n, d)
  { num: n / g, den: d / g, }
}

///|
/// Construct an exact rational from small `Int` numerator and denominator.
pub fn BigRat::from_ints(num : Int, den : Int) -> BigRat raise LatticeError {
  BigRat::new(BigInt::from_int(num), BigInt::from_int(den))
}

///|
/// Construct an exact rational representing an arbitrary-precision integer.
pub fn BigRat::from_bigint(n : BigInt) -> BigRat {
  { num: n, den: 1N, }
}

///|
/// Construct an exact rational from an `Int`.
pub fn BigRat::from_int(n : Int) -> BigRat {
  { num: BigInt::from_int(n), den: 1N, }
}

///|
/// Exact rational zero (`0/1`).
pub fn BigRat::zero() -> BigRat {
  { num: 0N, den: 1N, }
}

///|
/// Exact rational one (`1/1`).
pub fn BigRat::one() -> BigRat {
  { num: 1N, den: 1N, }
}

///|
/// Return the reduced numerator.
pub fn BigRat::num(self : BigRat) -> BigInt {
  self.num
}

///|
/// Return the strictly positive reduced denominator.
pub fn BigRat::den(self : BigRat) -> BigInt {
  self.den
}

///|
/// Return `true` iff the rational equals zero.
pub fn BigRat::is_zero(self : BigRat) -> Bool {
  self.num.is_zero()
}

///|
/// Return `true` iff the rational is strictly positive.
pub fn BigRat::is_positive(self : BigRat) -> Bool {
  self.num > 0N
}

///|
/// Return `true` iff the rational is strictly negative.
pub fn BigRat::is_negative(self : BigRat) -> Bool {
  self.num < 0N
}

///|
/// Return the absolute value `|self|`.
pub fn BigRat::abs(self : BigRat) -> BigRat {
  if self.num < 0N {
    { num: -self.num, den: self.den, }
  } else {
    self
  }
}

///|
/// Exact negation `-self`.
pub impl Neg for BigRat with fn neg(self : BigRat) -> BigRat {
  { num: -self.num, den: self.den, }
}

///|
/// Exact addition `self + other`, avoiding unnecessary intermediate growth by
/// dividing out `gcd(self.den, other.den)`.
pub impl Add for BigRat with fn add(self : BigRat, other : BigRat) -> BigRat {
  if self.num.is_zero() {
    return other
  }
  if other.num.is_zero() {
    return self
  }
  let g = gcd_bi(self.den, other.den)
  let d1 = self.den / g
  let d2 = other.den / g
  let n = self.num * d2 + other.num * d1
  if n.is_zero() {
    return { num: 0N, den: 1N, }
  }
  let g2 = gcd_bi(n, g)
  { num: n / g2, den: d1 * (other.den / g2), }
}

///|
/// Exact subtraction `self - other`.
pub impl Sub for BigRat with fn sub(self : BigRat, other : BigRat) -> BigRat {
  self + -other
}

///|
/// Exact multiplication `self * other` with cross-cancellation.
pub impl Mul for BigRat with fn mul(self : BigRat, other : BigRat) -> BigRat {
  if self.num.is_zero() || other.num.is_zero() {
    return { num: 0N, den: 1N, }
  }
  let g1 = gcd_bi(self.num, other.den)
  let g2 = gcd_bi(other.num, self.den)
  {
    num: self.num / g1 * (other.num / g2),
    den: self.den / g2 * (other.den / g1),
  }
}

///|
/// Exact division `self / other`.
/// Raises `LatticeError::DivisionByZero` if `other == 0`.
pub fn BigRat::div(self : BigRat, other : BigRat) -> BigRat raise LatticeError {
  if other.num.is_zero() {
    raise DivisionByZero("BigRat::div: division by zero")
  }
  if self.num.is_zero() {
    return { num: 0N, den: 1N, }
  }
  let (on, od) = if other.num < 0N {
    (-other.den, -other.num)
  } else {
    (other.den, other.num)
  }
  let g1 = gcd_bi(self.num, od)
  let g2 = gcd_bi(on, self.den)
  { num: self.num / g1 * (on / g2), den: self.den / g2 * (od / g1), }
}

///|
/// Exact total ordering on rationals.
pub impl Compare for BigRat with fn compare(self : BigRat, other : BigRat) -> Int {
  (self.num * other.den).compare(other.num * self.den)
}

///|
/// Exact floor `floor(self)`: greatest integer `<= self`.
pub fn BigRat::floor(self : BigRat) -> BigInt {
  let q = self.num / self.den
  let r = self.num % self.den
  if r < 0N {
    q - 1N
  } else {
    q
  }
}

///|
/// Exact ceiling `ceil(self)`: smallest integer `>= self`.
pub fn BigRat::ceil(self : BigRat) -> BigInt {
  let q = self.num / self.den
  let r = self.num % self.den
  if r > 0N {
    q + 1N
  } else {
    q
  }
}

///|
/// Nearest integer `floor(self + 1/2)`.
/// Guarantees `|self - BigRat::from_bigint(q)| <= 1/2` (with half-integers
/// `k + 1/2` rounded up to `k + 1`).
pub fn BigRat::round_nearest(self : BigRat) -> BigInt {
  // floor((2*num + den) / (2*den))
  let num2 = self.num * 2N + self.den
  let den2 = self.den * 2N
  let q = num2 / den2
  let r = num2 % den2
  if r < 0N {
    q - 1N
  } else {
    q
  }
}

///|
/// Convert a `BigRat` to an approximate IEEE 754 `Double` for display or
/// diagnostics. Exact algorithms never depend on this conversion.
pub fn BigRat::to_double_approx(self : BigRat) -> Double {
  if self.num.is_zero() {
    return 0.0
  }
  let neg = self.num < 0N
  let an = abs_bi(self.num)
  let ad = self.den
  // Shift numerator/denominator so quotient lands in ~[2^53, 2^55]
  let bn = an.bit_length()
  let bd = ad.bit_length()
  let shift = 54 - (bn - bd)
  let scaled = if shift >= 0 { (an << shift) / ad } else { an / (ad << -shift) }
  let mut v = scaled.to_int64().to_double()
  // Multiply by 2^(-shift)
  let mut s = -shift
  while s > 0 {
    v = v * 2.0
    s -= 1
  }
  while s < 0 {
    v = v * 0.5
    s += 1
  }
  if neg {
    -v
  } else {
    v
  }
}

///|
/// Format as `"num"` when denominator is 1, otherwise `"num/den"`.
pub impl Show for BigRat with fn output(self : BigRat, logger : &Logger) -> Unit {
  if self.den == 1N {
    logger.write_string(self.num.to_string())
  } else {
    logger.write_string(self.num.to_string())
    logger.write_char('/')
    logger.write_string(self.den.to_string())
  }
}
