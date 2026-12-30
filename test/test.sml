(* test.sml

   Strict-TDD suite for `Complex`. Real values are compared with an explicit
   epsilon tolerance (`approx`/`approxC`) since the library is built on
   floating-point `real`; the same `eps` is shared by every check so failures
   are legible and identical across MLton and Poly/ML. *)

structure Tests =
struct

  structure C = Complex

  val eps = 1E~9
  val pi  = Math.pi

  (* Tolerance helpers. *)
  fun approx eps (a, b) = Real.abs (a - b) <= eps
  fun approxC eps (z, w) =
    approx eps (C.re z, C.re w) andalso approx eps (C.im z, C.im w)

  (* Sum a list of complex numbers (left fold over `add`). *)
  fun sumC xs = List.foldl C.add (C.complex (0.0, 0.0)) xs

  (* The n complex n-th roots of unity: exp(2*pi*i*k/n), k = 0 .. n-1. *)
  fun rootsOfUnity n =
    List.tabulate
      (n, fn k => C.exp (C.complex (0.0, 2.0 * pi * real k / real n)))

  fun runAll () =
    let
      val i = C.complex (0.0, 1.0)

      (* ---- Constructors / accessors ---- *)
      val () = Harness.section "Constructors and accessors"
      val () = Harness.check "re" (approx eps (3.0, C.re (C.complex (3.0, ~4.0))))
      val () = Harness.check "im" (approx eps (~4.0, C.im (C.complex (3.0, ~4.0))))
      val () = Harness.check "i = (0, 1)"
                 (approxC eps (i, C.complex (0.0, 1.0)))

      (* ---- Field operations ---- *)
      val () = Harness.section "Arithmetic"
      val () = Harness.check "add"
                 (approxC eps
                    (C.add (C.complex (1.0, 2.0), C.complex (3.0, ~5.0)),
                     C.complex (4.0, ~3.0)))
      val () = Harness.check "sub"
                 (approxC eps
                    (C.sub (C.complex (1.0, 2.0), C.complex (3.0, ~5.0)),
                     C.complex (~2.0, 7.0)))
      val () = Harness.check "mul (i*i = ~1)"
                 (approxC eps (C.mul (i, i), C.complex (~1.0, 0.0)))
      val () = Harness.check "divide ((1+i)/(1+i) = 1)"
                 (approxC eps
                    (C.divide (C.complex (1.0, 1.0), C.complex (1.0, 1.0)),
                     C.complex (1.0, 0.0)))
      val () = Harness.check "scale"
                 (approxC eps
                    (C.scale (2.0, C.complex (1.5, ~3.0)), C.complex (3.0, ~6.0)))

      (* ---- mul matches polar-form multiplication ---- *)
      val () = Harness.section "Polar-form multiplication"
      val z1 = C.complex (1.0, 2.0)
      val z2 = C.complex (3.0, ~1.0)
      val prod = C.mul (z1, z2)
      val () = Harness.check "modulus multiplies"
                 (approx eps (C.abs prod, C.abs z1 * C.abs z2))
      val () = Harness.check "mul = fromPolar (moduli*, args+)"
                 (approxC eps
                    (prod,
                     C.fromPolar
                       {r = C.abs z1 * C.abs z2, theta = C.arg z1 + C.arg z2}))

      (* ---- Euler's identity ---- *)
      val () = Harness.section "Euler's identity"
      val () = Harness.check "exp(i*pi) = ~1"
                 (approxC eps (C.exp (C.complex (0.0, pi)), C.complex (~1.0, 0.0)))
      val () = Harness.check "exp(0) = 1"
                 (approxC eps (C.exp (C.complex (0.0, 0.0)), C.complex (1.0, 0.0)))

      (* ---- n-th roots of unity sum to zero ---- *)
      val () = Harness.section "Roots of unity sum to zero"
      val () = Harness.check "n = 3" (approxC eps (sumC (rootsOfUnity 3), C.complex (0.0, 0.0)))
      val () = Harness.check "n = 5" (approxC eps (sumC (rootsOfUnity 5), C.complex (0.0, 0.0)))
      val () = Harness.check "n = 8" (approxC eps (sumC (rootsOfUnity 8), C.complex (0.0, 0.0)))

      (* ---- sqrt / ln / exp inverse relationships ---- *)
      val () = Harness.section "sqrt, ln, exp"
      val zr = C.complex (3.0, 4.0)
      val () = Harness.check "sqrt(z)^2 = z"
                 (approxC eps (let val s = C.sqrt zr in C.mul (s, s) end, zr))
      val () = Harness.check "sqrt(~1) = i"
                 (approxC eps (C.sqrt (C.complex (~1.0, 0.0)), i))
      val zl = C.complex (0.5, 1.0)   (* im in principal range (~pi, pi] *)
      val () = Harness.check "ln(exp z) = z"
                 (approxC eps (C.ln (C.exp zl), zl))
      val () = Harness.check "exp(ln z) = z"
                 (approxC eps (C.exp (C.ln zr), zr))

      (* ---- pow ---- *)
      val () = Harness.section "pow"
      val () = Harness.check "z^2 = z*z"
                 (approxC eps
                    (C.pow (zr, C.complex (2.0, 0.0)), C.mul (zr, zr)))
      val () = Harness.check "z^1 = z"
                 (approxC eps (C.pow (zr, C.complex (1.0, 0.0)), zr))

      (* ---- trigonometric functions ---- *)
      val () = Harness.section "Trigonometric functions"
      (* Real arguments agree with Math.{sin,cos,tan}. *)
      val () = Harness.check "sin(real) = Math.sin"
                 (approxC eps
                    (C.sin (C.complex (0.7, 0.0)),
                     C.complex (Math.sin 0.7, 0.0)))
      val () = Harness.check "cos(real) = Math.cos"
                 (approxC eps
                    (C.cos (C.complex (0.7, 0.0)),
                     C.complex (Math.cos 0.7, 0.0)))
      (* sin i = i sinh 1, cos i = cosh 1 (canonical values). *)
      val () = Harness.check "sin(i) = i*sinh(1)"
                 (approxC eps
                    (C.sin i, C.complex (0.0, 1.1752011936438014)))
      val () = Harness.check "cos(i) = cosh(1)"
                 (approxC eps
                    (C.cos i, C.complex (1.5430806348152437, 0.0)))
      val () = Harness.check "tan = sin/cos"
                 (approxC eps
                    (C.tan zl, C.divide (C.sin zl, C.cos zl)))
      (* Pythagorean identity sin^2 z + cos^2 z = 1. *)
      val () = Harness.check "sin^2 + cos^2 = 1"
                 (approxC eps
                    (C.add (C.mul (C.sin zl, C.sin zl),
                            C.mul (C.cos zl, C.cos zl)),
                     C.complex (1.0, 0.0)))

      (* ---- hyperbolic functions ---- *)
      val () = Harness.section "Hyperbolic functions"
      val () = Harness.check "sinh(i) = i*sin(1)"
                 (approxC eps
                    (C.sinh i, C.complex (0.0, Math.sin 1.0)))
      val () = Harness.check "cosh(i) = cos(1)"
                 (approxC eps
                    (C.cosh i, C.complex (Math.cos 1.0, 0.0)))
      val () = Harness.check "cosh^2 - sinh^2 = 1"
                 (approxC eps
                    (C.sub (C.mul (C.cosh zl, C.cosh zl),
                            C.mul (C.sinh zl, C.sinh zl)),
                     C.complex (1.0, 0.0)))
      val () = Harness.check "tanh = sinh/cosh"
                 (approxC eps
                    (C.tanh zl, C.divide (C.sinh zl, C.cosh zl)))
      (* sin(iz) = i sinh(z). *)
      val () = Harness.check "sin(iz) = i*sinh(z)"
                 (approxC eps
                    (C.sin (C.mul (i, zl)), C.mul (i, C.sinh zl)))

      (* ---- inverse trigonometric functions ---- *)
      val () = Harness.section "Inverse trigonometric functions"
      val () = Harness.check "atan(1) = pi/4"
                 (approxC eps
                    (C.atan (C.complex (1.0, 0.0)), C.complex (pi / 4.0, 0.0)))
      val () = Harness.check "asin(sin z) = z"
                 (approxC eps (C.asin (C.sin zl), zl))
      val () = Harness.check "acos(cos z) = z"
                 (approxC eps (C.acos (C.cos zl), zl))
      val () = Harness.check "atan(tan z) = z"
                 (approxC eps (C.atan (C.tan zl), zl))
      (* asin of a real > 1 has a known complex principal value. *)
      val () = Harness.check "asin(2) principal value"
                 (approxC eps
                    (C.asin (C.complex (2.0, 0.0)),
                     C.complex (1.5707963267948966, ~1.3169578969248166)))

      (* ---- inverse hyperbolic functions ---- *)
      val () = Harness.section "Inverse hyperbolic functions"
      val () = Harness.check "asinh(sinh z) = z"
                 (approxC eps (C.asinh (C.sinh zl), zl))
      val () = Harness.check "acosh(cosh z) = z"
                 (approxC eps (C.acosh (C.cosh zl), zl))
      val () = Harness.check "atanh(tanh z) = z"
                 (approxC eps (C.atanh (C.tanh zl), zl))
      val () = Harness.check "atanh(0.5) = 0.5*ln 3"
                 (approxC eps
                    (C.atanh (C.complex (0.5, 0.0)),
                     C.complex (0.5 * Math.ln 3.0, 0.0)))

      (* ---- nthRoots ---- *)
      val () = Harness.section "nthRoots"
      (* Each n-th root, raised to the n-th power, returns z. *)
      val cubeRoots = C.nthRoots (zr, 3)
      val () = Harness.checkInt "nthRoots count" (3, List.length cubeRoots)
      val () = Harness.check "each cube root ^3 = z"
                 (List.all
                    (fn w => approxC eps (C.pow (w, C.complex (3.0, 0.0)), zr))
                    cubeRoots)
      (* The n n-th roots sum to zero for n >= 2. *)
      val () = Harness.check "n-th roots sum to 0"
                 (approxC eps (sumC (C.nthRoots (C.complex (8.0, 0.0), 5)),
                               C.complex (0.0, 0.0)))
      (* Cube roots of 8 have modulus 2; principal root is 2. *)
      val () = Harness.check "principal cube root of 8 = 2"
                 (approxC eps
                    (hd (C.nthRoots (C.complex (8.0, 0.0), 3)),
                     C.complex (2.0, 0.0)))
      val () = Harness.checkRaises "nthRoots 0 raises"
                 (fn () => C.nthRoots (zr, 0))

      (* ---- conj / abs / arg identities ---- *)
      val () = Harness.section "conj, abs, arg identities"
      val () = Harness.check "conj(conj z) = z"
                 (approxC eps (C.conj (C.conj zr), zr))
      val () = Harness.check "abs(conj z) = abs z"
                 (approx eps (C.abs (C.conj zr), C.abs zr))
      val () = Harness.check "arg(conj z) = ~arg z"
                 (approx eps (C.arg (C.conj zr), ~ (C.arg zr)))
      val () = Harness.check "z * conj z = |z|^2 (real)"
                 (approxC eps
                    (C.mul (zr, C.conj zr),
                     C.complex (C.abs zr * C.abs zr, 0.0)))
      val () = Harness.check "abs = hypot"
                 (approx eps (C.abs zr, 5.0))
      val () = Harness.check "arg(1+i) = pi/4"
                 (approx eps (C.arg (C.complex (1.0, 1.0)), pi / 4.0))

      (* ---- polar round-trip ---- *)
      val () = Harness.section "Polar round-trip"
      val {r, theta} = C.toPolar zr
      val () = Harness.check "fromPolar o toPolar = id"
                 (approxC eps (C.fromPolar {r = r, theta = theta}, zr))

      (* ---- toString ---- *)
      val () = Harness.section "toString"
      val () = Harness.checkString "positive imaginary"
                 ("1.000000 + 2.000000i", C.toString (C.complex (1.0, 2.0)))
      val () = Harness.checkString "negative imaginary"
                 ("3.000000 - 4.000000i", C.toString (C.complex (3.0, ~4.0)))

      (* The sign and the digits come from the exactly rounded value. *)
      val () = Harness.section "toString: range, sign and rounding"
      fun showIs name (expected, a, b) =
        Harness.checkString name (expected, C.toString (C.complex (a, b)))
      val nan = 0.0 / 0.0
      val two100 = Math.pow (2.0, 100.0)
      val () = showIs "2147.483647" ("2147.483647 + 0.000000i", 2147.483647, 0.0)
      val () = showIs "2147.483648" ("2147.483648 + 0.000000i", 2147.483648, 0.0)
      val () = showIs "5000" ("5000.000000 - 5000.000000i", 5000.0, ~5000.0)
      val () = showIs "1e15" ("1000000000000000.000000 + 0.000000i", 1E15, 0.0)
      val () = showIs "2^100"
                 ("-1267650600228229401496703205376.000000 + 0.000000i",
                  ~two100, 0.0)
      (* 2^52 + 1: Poly/ML 5.9.2 converts such odd integers off by one *)
      val () = showIs "2^52 + 1"
                 ("4503599627370497.000000 + 0.000000i", 4503599627370497.0, 0.0)
      val () = showIs "nan" ("nan + nani", nan, nan)
      val () = showIs "infinities" ("-inf - infi", Real.negInf, Real.negInf)
      val () = showIs "inf" ("inf + infi", Real.posInf, Real.posInf)
      val () = Harness.checkString "conj of a real has no stray minus"
                 ("1.000000 + 0.000000i",
                  C.toString (C.conj (C.complex (1.0, 0.0))))
      val () = showIs "negative parts that round to zero"
                 ("0.000000 + 0.000000i", ~1E~9, ~4E~7)
      val () = showIs "smallest negative that does not"
                 ("-0.000001 - 0.000001i", ~6E~7, ~6E~7)
      val () = showIs "rounds once, from the exact value"
                 ("0.000003 + 0.000000i", 2.5E~6, 0.0)
      val () = showIs "exact ties go to even"
                 ("0.007812 + 0.023438i", 0.0078125, 0.0234375)
      val () = showIs "carry into the whole part"
                 ("1.000000 - 10.000000i", 0.9999996, ~9.9999996)

      (* Relative closeness per component; zero must be matched exactly. *)
      fun close1 (x, y) =
        Real.== (x, y) orelse Real.abs (x - y) <= 1E~13 * Real.abs y
      fun closeTo name (z, (x, y)) =
        Harness.check name (close1 (C.re z, x) andalso close1 (C.im z, y))
      val inf = Real.posInf

      (* ---- abs / divide / sqrt away from moderate magnitudes ---- *)
      val () = Harness.section "abs, divide, sqrt: extreme magnitudes"
      val () = Harness.check "abs huge"
                 (close1 (C.abs (C.complex (3E200, ~4E200)), 5E200))
      val () = Harness.check "abs tiny"
                 (close1 (C.abs (C.complex (3E~200, 4E~200)), 5E~200))
      val () = Harness.check "abs of zero and infinity"
                 (Real.== (C.abs (C.complex (0.0, 0.0)), 0.0)
                  andalso Real.== (C.abs (C.complex (1.0, Real.negInf)), inf))
      val big = C.complex (1E200, 1E200)
      val () = closeTo "divide huge by huge" (C.divide (big, big), (1.0, 0.0))
      val () = closeTo "divide near the largest real"
                 (C.divide (C.complex (1.5E308, 1.5E308),
                            C.complex (1.5E308, 1.5E308)), (1.0, 0.0))
      val () = closeTo "divide by tiny"
                 (C.divide (C.complex (1.0, 0.0), C.complex (1E~200, 0.0)),
                  (1E200, 0.0))
      val () = closeTo "divide tiny by tiny"
                 (C.divide (C.complex (4E~200, 2E~200), C.complex (1E~200, 1E~200)),
                  (3.0, ~1.0))
      val () = closeTo "divide subnormal by subnormal"
                 (let val u = Math.pow (2.0, ~1070.0)
                  in C.divide (C.complex (3.0 * u, 5.0 * u),
                               C.complex (2.0 * u, u)) end, (2.2, 1.4))
      val () = closeTo "divide by a subnormal, result close to overflow"
                 (C.divide (C.complex (Math.pow (2.0, ~40.0), 0.0),
                            C.complex (Math.pow (2.0, ~1060.0), 0.0)),
                  (Math.pow (2.0, 1020.0), 0.0))
      val () = closeTo "divide by the smallest real"
                 (C.divide (C.complex (2.0, 0.0),
                            C.complex (Math.pow (2.0, ~1074.0), 0.0)),
                  (inf, 0.0))
      val () = closeTo "divide zero by tiny"
                 (C.divide (C.complex (0.0, 0.0), C.complex (1E~200, 0.0)),
                  (0.0, 0.0))
      val () = Harness.check "divide by zero is still NaN"
                 (Real.isNan (C.re (C.divide (C.complex (1.0, 0.0),
                                              C.complex (0.0, 0.0)))))
      val () = closeTo "sqrt(~1) is exactly i"
                 (C.sqrt (C.complex (~1.0, 0.0)), (0.0, 1.0))
      val () = Harness.check "sqrt(~3+4i) is exactly 1+2i"
                 (let val s = C.sqrt (C.complex (~3.0, 4.0))
                  in Real.== (C.re s, 1.0) andalso Real.== (C.im s, 2.0) end)
      val () = closeTo "sqrt(~3-4i)"
                 (C.sqrt (C.complex (~3.0, ~4.0)), (1.0, ~2.0))
      val () = closeTo "sqrt(3+4i)" (C.sqrt (C.complex (3.0, 4.0)), (2.0, 1.0))
      val () = closeTo "sqrt(0)" (C.sqrt (C.complex (0.0, 0.0)), (0.0, 0.0))
      val () = closeTo "sqrt huge"
                 (C.sqrt (C.complex (~3E306, 4E306)), (1E153, 2E153))
      val () = closeTo "sqrt tiny"
                 (C.sqrt (C.complex (3E~300, 4E~300)), (2E~150, 1E~150))

      (* ---- pow with a zero base or exponent ---- *)
      val () = Harness.section "pow: zero base"
      val zero = C.complex (0.0, 0.0)
      val () = closeTo "0^2 = 0" (C.pow (zero, C.complex (2.0, 0.0)), (0.0, 0.0))
      val () = closeTo "0^(1/2+i) = 0"
                 (C.pow (zero, C.complex (0.5, 1.0)), (0.0, 0.0))
      val () = closeTo "0^0 = 1" (C.pow (zero, zero), (1.0, 0.0))
      val () = closeTo "z^0 = 1" (C.pow (zr, zero), (1.0, 0.0))
      val () = Harness.check "0^~1 and 0^i are NaN"
                 (Real.isNan (C.re (C.pow (zero, C.complex (~1.0, 0.0))))
                  andalso Real.isNan (C.re (C.pow (zero, i))))

      (* ---- overflow next to an exact zero ---- *)
      val () = Harness.section "exp, sin, cos, sinh, cosh: overflow on an axis"
      val () = closeTo "exp(710)" (C.exp (C.complex (710.0, 0.0)), (inf, 0.0))
      val () = closeTo "sinh(~800)"
                 (C.sinh (C.complex (~800.0, 0.0)), (~inf, 0.0))
      val () = closeTo "cosh(800)" (C.cosh (C.complex (800.0, 0.0)), (inf, 0.0))
      val () = closeTo "sin(800i)" (C.sin (C.complex (0.0, 800.0)), (0.0, inf))
      val () = closeTo "cos(800i)" (C.cos (C.complex (0.0, 800.0)), (inf, 0.0))

      val () = Harness.section "tan, tanh: large arguments"
      val () = Harness.check "tan(1+356i) = i"
                 (approxC 1E~15 (C.tan (C.complex (1.0, 356.0)), i))
      val () = Harness.check "tan(1-1000i) = ~i"
                 (approxC 1E~15
                    (C.tan (C.complex (1.0, ~1000.0)), C.complex (0.0, ~1.0)))
      val () = Harness.check "tanh(356+i) = 1"
                 (approxC 1E~15
                    (C.tanh (C.complex (356.0, 1.0)), C.complex (1.0, 0.0)))
      val () = Harness.check "tanh(~1000+i) = ~1"
                 (approxC 1E~15
                    (C.tanh (C.complex (~1000.0, 1.0)), C.complex (~1.0, 0.0)))
      (* The formula switches at 20; both sides must agree. *)
      val () = Harness.check "tanh is continuous at the switch"
                 (approxC 1E~15 (C.tanh (C.complex (20.0, 1.0)),
                                 C.tanh (C.complex (20.0000001, 1.0))))

      (* ---- inverse functions against reference values ----
         Expected values from CPython's cmath. *)
      val () = Harness.section "Inverse functions: reference values"
      val () = closeTo "acosh(2.0, 1.0)"
                 (C.acosh (C.complex (2.0, 1.0)),
                  (1.4693517443681852, 0.5073563032171445))
      val () = closeTo "acosh(2.0, ~1.0)"
                 (C.acosh (C.complex (2.0, ~1.0)),
                  (1.4693517443681852, ~0.5073563032171445))
      val () = closeTo "acosh(~2.0, 1.0)"
                 (C.acosh (C.complex (~2.0, 1.0)),
                  (1.4693517443681852, 2.6342363503726487))
      val () = closeTo "acosh(~2.0, ~1.0)"
                 (C.acosh (C.complex (~2.0, ~1.0)),
                  (1.4693517443681852, ~2.6342363503726487))
      val () = closeTo "acosh(~2.0, 0.0)"
                 (C.acosh (C.complex (~2.0, 0.0)),
                  (1.3169578969248166, 3.141592653589793))
      val () = closeTo "acosh(0.5, 0.0)"
                 (C.acosh (C.complex (0.5, 0.0)),
                  (0.0, 1.0471975511965979))
      val () = closeTo "acosh(~100000000.0, 3.0)"
                 (C.acosh (C.complex (~100000000.0, 3.0)),
                  (19.11382792451231, 3.1415926235897933))
      val () = closeTo "asin(~100000000.0, 2.0)"
                 (C.asin (C.complex (~100000000.0, 2.0)),
                  (~1.5707963067948967, 19.11382792451231))
      val () = closeTo "asin(100000000.0, ~2.0)"
                 (C.asin (C.complex (100000000.0, ~2.0)),
                  (1.5707963067948967, ~19.11382792451231))
      val () = closeTo "asin(3.0, 100000000.0)"
                 (C.asin (C.complex (3.0, 100000000.0)),
                  (2.9999999999999984E~08, 19.11382792451231))
      val () = closeTo "asin(~1E150, 1E150)"
                 (C.asin (C.complex (~1E150, 1E150)),
                  (~0.7853981633974483, 346.4274847199468))
      val () = closeTo "asin(1E~20, 1E~20)"
                 (C.asin (C.complex (1E~20, 1E~20)),
                  (1E~20, 1E~20))
      val () = closeTo "asin(~0.75, ~1E~09)"
                 (C.asin (C.complex (~0.75, ~1E~09)),
                  (~0.848062078981481, ~1.511857892036909E~09))
      val () = closeTo "asin(1.0, 1E~12)"
                 (C.asin (C.complex (1.0, 1E~12)),
                  (1.5707953267948966, 1.0000000000000834E~06))
      val () = closeTo "asin(1.25, 0.5)"
                 (C.asin (C.complex (1.25, 0.5)),
                  (1.0611857724687426, 0.8988936293694825))
      val () = closeTo "asin(~0.999, 0.01)"
                 (C.asin (C.complex (~0.999, 0.01)),
                  (~1.4657486844858265, 0.0952262225617376))
      val () = closeTo "acos(~100000000.0, 2.0)"
                 (C.acos (C.complex (~100000000.0, 2.0)),
                  (3.1415926335897932, ~19.11382792451231))
      val () = closeTo "acos(100000000.0, ~2.0)"
                 (C.acos (C.complex (100000000.0, ~2.0)),
                  (1.9999999999999997E~08, 19.11382792451231))
      val () = closeTo "acos(3.0, 100000000.0)"
                 (C.acos (C.complex (3.0, 100000000.0)),
                  (1.5707962967948967, ~19.11382792451231))
      val () = closeTo "acos(~1E150, 1E150)"
                 (C.acos (C.complex (~1E150, 1E150)),
                  (2.356194490192345, ~346.4274847199468))
      val () = closeTo "acos(1E~20, 1E~20)"
                 (C.acos (C.complex (1E~20, 1E~20)),
                  (1.5707963267948966, ~1E~20))
      val () = closeTo "acos(~0.75, ~1E~09)"
                 (C.acos (C.complex (~0.75, ~1E~09)),
                  (2.4188584057763776, 1.511857892036909E~09))
      val () = closeTo "acos(1.0, 1E~12)"
                 (C.acos (C.complex (1.0, 1E~12)),
                  (9.999999999999165E~07, ~1.0000000000000834E~06))
      val () = closeTo "acos(1.25, 0.5)"
                 (C.acos (C.complex (1.25, 0.5)),
                  (0.509610554326154, ~0.8988936293694825))
      val () = closeTo "acos(~0.999, 0.01)"
                 (C.acos (C.complex (~0.999, 0.01)),
                  (3.0365450112807233, ~0.0952262225617376))
      val () = closeTo "asin(~100000000.0, 0.0)"
                 (C.asin (C.complex (~100000000.0, 0.0)),
                  (~1.5707963267948966, 19.11382792451231))
      val () = closeTo "acos(~100000000.0, 0.0)"
                 (C.acos (C.complex (~100000000.0, 0.0)),
                  (3.141592653589793, ~19.11382792451231))
      val () = closeTo "asinh(~100000.0, 0.0)"
                 (C.asinh (C.complex (~100000.0, 0.0)),
                  (~12.206072645555174, 0.0))
      val () = closeTo "asinh(~100000000.0, 0.0)"
                 (C.asinh (C.complex (~100000000.0, 0.0)),
                  (~19.11382792451231, 0.0))
      val () = closeTo "asinh(1E~20, 0.0)"
                 (C.asinh (C.complex (1E~20, 0.0)),
                  (1E~20, 0.0))
      val () = closeTo "asinh(~100000000.0, ~2.0)"
                 (C.asinh (C.complex (~100000000.0, ~2.0)),
                  (~19.11382792451231, ~1.9999999999999994E~08))
      val () = closeTo "asinh(1E150, ~1E150)"
                 (C.asinh (C.complex (1E150, ~1E150)),
                  (346.4274847199468, ~0.7853981633974483))
      val () = closeTo "asinh(0.5, 1.25)"
                 (C.asinh (C.complex (0.5, 1.25)),
                  (0.8988936293694825, 1.0611857724687426))
      val () = closeTo "atanh(1E~20, 0.0)"
                 (C.atanh (C.complex (1E~20, 0.0)),
                  (1E~20, 0.0))
      val () = closeTo "atanh(1E~10, 0.0)"
                 (C.atanh (C.complex (1E~10, 0.0)),
                  (1E~10, 0.0))
      val () = closeTo "atanh(~1E~10, 1E~12)"
                 (C.atanh (C.complex (~1E~10, 1E~12)),
                  (~1E~10, 1E~12))
      val () = closeTo "atanh(1E150, ~1E150)"
                 (C.atanh (C.complex (1E150, ~1E150)),
                  (5.000000000000001E~151, ~1.5707963267948966))
      val () = closeTo "atanh(~3.0, 1E~20)"
                 (C.atanh (C.complex (~3.0, 1E~20)),
                  (~0.34657359027997264, 1.5707963267948966))
      val () = closeTo "atanh(1.0, 1E~09)"
                 (C.atanh (C.complex (1.0, 1E~09)),
                  (10.708206508753179, 0.7853981636474483))
      val () = closeTo "atanh(0.75, ~1.5)"
                 (C.atanh (C.complex (0.75, ~1.5)),
                  (0.207933335961523, ~1.05713696075397))
      val () = closeTo "atan(1E~20, 0.0)"
                 (C.atan (C.complex (1E~20, 0.0)),
                  (1E~20, 0.0))
      val () = closeTo "atan(1E~10, 0.0)"
                 (C.atan (C.complex (1E~10, 0.0)),
                  (1E~10, 0.0))
      val () = closeTo "atan(~1E~10, 1E~12)"
                 (C.atan (C.complex (~1E~10, 1E~12)),
                  (~1E~10, 9.999999999999998E~13))
      val () = closeTo "atan(1E150, ~1E150)"
                 (C.atan (C.complex (1E150, ~1E150)),
                  (1.5707963267948966, ~5.000000000000001E~151))
      val () = closeTo "atan(~3.0, 1E~20)"
                 (C.atan (C.complex (~3.0, 1E~20)),
                  (~1.2490457723982544, 1E~21))
      val () = closeTo "atan(1.0, 1E~09)"
                 (C.atan (C.complex (1.0, 1E~09)),
                  (0.7853981633974483, 5E~10))
      val () = closeTo "atan(0.75, ~1.5)"
                 (C.atan (C.complex (0.75, ~1.5)),
                  (1.2251278624101656, ~0.5315996311919018))
      val () = closeTo "atanh(1)" (C.atanh (C.complex (1.0, 0.0)), (inf, 0.0))
      val () = closeTo "atanh(~1)" (C.atanh (C.complex (~1.0, 0.0)), (~inf, 0.0))
      val () = closeTo "atan(i)" (C.atan i, (0.0, inf))

      (* ---- properties (sml-check) ---- *)
      val () = Harness.section "Complex: properties (sml-check)"

      (* Generator: bound the range to keep floating error small and avoid
         abs/mul overflow surprises. |a*b| can be up to ~2e4 with this range,
         still comfortably in double precision. *)
      val genComponent = Check.realRange (~100.0, 100.0)
      val genC : Complex.t Check.gen =
        Check.map C.complex (Check.tuple2 (genComponent, genComponent))

      fun fmtR x =
        let val s = Real.fmt (StringCvt.FIX (SOME 6)) x
        in if s = "-0.000000" then "0.000000" else s end
      fun showC z = "(" ^ fmtR (C.re z) ^ " + " ^ fmtR (C.im z) ^ "i)"

      (* a + b - b = a *)
      val () =
        Harness.check "prop: a + b - b = a"
          (case Check.quickCheck
                  (Check.forAll (Check.tuple2 (genC, genC))
                     (fn (a, b) => showC a ^ ", " ^ showC b)
                     (fn (a, b) => approxC eps (C.sub (C.add (a, b), b), a))) of
               Check.Passed _ => true
             | Check.Failed _ => false)

      (* conj (conj a) = a *)
      val () =
        Harness.check "prop: conj (conj a) = a"
          (case Check.quickCheck
                  (Check.forAll genC showC
                     (fn a => approxC eps (C.conj (C.conj a), a))) of
               Check.Passed _ => true
             | Check.Failed _ => false)

      (* abs (a * b) = abs a * abs b -- magnitude multiplication accumulates
         more floating error than addition, so this needs a much more
         generous epsilon than the additive identities above. *)
      val () =
        let val eps2 = 1E~6
        in
          Harness.check "prop: abs (a * b) = abs a * abs b"
            (case Check.quickCheck
                    (Check.forAll (Check.tuple2 (genC, genC))
                       (fn (a, b) => showC a ^ ", " ^ showC b)
                       (fn (a, b) =>
                          approx eps2 (C.abs (C.mul (a, b)), C.abs a * C.abs b))) of
                 Check.Passed _ => true
               | Check.Failed _ => false)
        end
    in
      ()
    end

  fun run () = (Harness.reset (); runAll (); Harness.run ())
end
