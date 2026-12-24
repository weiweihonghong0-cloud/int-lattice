///|
fn format_poly(coeffs : Array[BigInt]) -> String {
  let sb = StringBuilder()
  let mut first = true
  for d = coeffs.length() - 1; d >= 0; d = d - 1 {
    let c = coeffs[d]
    if c.is_zero() {
      continue
    }
    if !first {
      if c > 0N {
        sb.write_string(" + ")
      } else {
        sb.write_string(" - ")
      }
    } else if c < 0N {
      sb.write_string("-")
    }
    let abs_c = if c < 0N { -c } else { c }
    if d == 0 || abs_c != 1N {
      sb.write_string(abs_c.to_string())
    }
    if d == 1 {
      sb.write_string("x")
    } else if d > 1 {
      sb.write_string("x^\{d}")
    }
    first = false
  }
  sb.write_string(" = 0")
  sb.to_string()
}

///|
fn main {
  try {
    // 1. Golden ratio phi = (1 + sqrt(5))/2 = 1.6180339887498948...
    let phi_vals : Array[BigInt] = [
      1000000000000000N, // 1
       1618033988749895N, // phi
       2618033988749895N, // phi^2
    ]
    let phi_poly = @lll.find_integer_relation(phi_vals, 1N)
    println("1. phi = (1+sqrt(5))/2  ->  \{format_poly(phi_poly)}")

    // 2. alpha = sqrt(2) + sqrt(3) = 3.1462643699419723...
    let alpha_vals : Array[BigInt] = [
      1000000000000000N, 3146264369941972N, 9898979485566356N, 31144806253528454N,
      97989794855663562N,
    ]
    let alpha_poly = @lll.find_integer_relation(alpha_vals, 1N)
    println("2. sqrt(2) + sqrt(3)    ->  \{format_poly(alpha_poly)}")

    // 3. beta = cos(2*pi/7) = 0.6234898018587335... -> 8x^3 + 4x^2 - 4x - 1 = 0
    let beta_vals : Array[BigInt] = [
      1000000000000000N, // 1
       623489801858734N, // beta
       388739533021843N, // beta^2
       242375133587778N, // beta^3
    ]
    let beta_poly = @lll.find_integer_relation(beta_vals, 1N)
    println("3. cos(2*pi/7)          ->  \{format_poly(beta_poly)}")
  } catch {
    err => println("error: \{err}")
  }
}
