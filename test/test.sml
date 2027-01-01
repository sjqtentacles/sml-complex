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


  (* ================================================================
     Second round: constants and predicates, integer and real powers,
     logarithms, reciprocal functions, text input and output, branch-cut
     conventions, and reference values for every transcendental function.
     Each group is its own function so that no single function grows large.
     ================================================================ *)

  val inf = Real.posInf
  val nan = Real.posInf - Real.posInf

  (* |z - w| <= tol * |w|: closeness relative to the modulus, so a component
     that should be 0 may be off by rounding in the other one. *)
  fun nearC tol (z, w) =
    C.equal (z, w) orelse C.abs (C.sub (z, w)) <= tol * C.abs w
  fun closeMod tol name (z, (x, y)) =
    Harness.check name (nearC tol (z, C.complex (x, y)))

  (* Both components identical, telling 0.0 from ~0.0. *)
  fun same1 (x, y) =
    Real.== (x, y) andalso Real.signBit x = Real.signBit y
  fun sameC (z, w) =
    same1 (C.re z, C.re w) andalso same1 (C.im z, C.im w)
  fun exactly name (z, (x, y)) =
    Harness.check name (C.equal (z, C.complex (x, y)))

  (* Point labels go through the library's own `fmt`, which prints the same
     bytes on both compilers. *)
  fun pt (a, b) = "(" ^ C.fmt (StringCvt.GEN (SOME 6)) (C.complex (a, b)) ^ ")"

  fun refTable tol name f rows =
    List.app
      (fn ((a, b), w) => closeMod tol (name ^ " " ^ pt (a, b)) (f (C.complex (a, b)), w))
      rows

  fun holds prop =
    case Check.quickCheck prop of
        Check.Passed _ => true
      | Check.Failed _ => false

  fun raisesDomain f = (ignore (f ()); false) handle Domain => true | _ => false
  fun raisesSize f = (ignore (f ()); false) handle Size => true | _ => false

  (* Reference values: mpmath 1.3.0 at 40 digits, rounded to double, and
     cross-checked against CPython cmath where it has the function. Points:
     every quadrant at two magnitudes and both axes (off the branch cuts
     whose side this library fixes differently from C99; see the cut tests). *)
  val ref0 = [
    ((0.75, 0.5), (1.8578422981009126, 1.0149438731896383)),
    ((~0.75, 0.5), (0.41454064950578356, 0.22646458896647165)),
    ((~0.75, ~0.5), (0.41454064950578356, ~0.22646458896647165)),
    ((0.75, ~0.5), (1.8578422981009126, ~1.0149438731896383)),
    ((2.5, 1.5), (0.8617555321138544, 12.151976650135886)),
    ((~2.5, 1.5), (0.005806463101551845, 0.08187937460273975)),
    ((~2.5, ~1.5), (0.005806463101551845, ~0.08187937460273975)),
    ((2.5, ~1.5), (0.8617555321138544, ~12.151976650135886)),
    ((0.5, 0.0), (1.6487212707001282, 0.0)),
    ((~0.5, 0.0), (0.6065306597126334, 0.0)),
    ((0.0, 0.5), (0.8775825618903728, 0.479425538604203)),
    ((0.0, ~0.5), (0.8775825618903728, ~0.479425538604203))]
  val ref1 = [
    ((0.75, 0.5), (~0.10381968238912224, 0.5880026035475675)),
    ((~0.75, 0.5), (~0.10381968238912224, 2.5535900500422257)),
    ((~0.75, ~0.5), (~0.10381968238912224, ~2.5535900500422257)),
    ((0.75, ~0.5), (~0.10381968238912224, ~0.5880026035475675)),
    ((2.5, 1.5), (1.0700330817481354, 0.5404195002705842)),
    ((~2.5, 1.5), (1.0700330817481354, 2.601173153319209)),
    ((~2.5, ~1.5), (1.0700330817481354, ~2.601173153319209)),
    ((2.5, ~1.5), (1.0700330817481354, ~0.5404195002705842)),
    ((0.5, 0.0), (~0.6931471805599453, 0.0)),
    ((~0.5, 0.0), (~0.6931471805599453, 3.141592653589793)),
    ((0.0, 0.5), (~0.6931471805599453, 1.5707963267948966)),
    ((0.0, ~0.5), (~0.6931471805599453, ~1.5707963267948966))]
  val ref2 = [
    ((0.75, 0.5), (0.9086770105119854, 0.27512526135016874)),
    ((~0.75, 0.5), (0.27512526135016874, 0.9086770105119854)),
    ((~0.75, ~0.5), (0.27512526135016874, ~0.9086770105119854)),
    ((0.75, ~0.5), (0.9086770105119854, ~0.27512526135016874)),
    ((2.5, 1.5), (1.645520578331163, 0.45578281419040484)),
    ((~2.5, 1.5), (0.45578281419040484, 1.645520578331163)),
    ((~2.5, ~1.5), (0.45578281419040484, ~1.645520578331163)),
    ((2.5, ~1.5), (1.645520578331163, ~0.45578281419040484)),
    ((0.5, 0.0), (0.7071067811865476, 0.0)),
    ((~0.5, 0.0), (0.0, 0.7071067811865476)),
    ((0.0, 0.5), (0.5, 0.5)),
    ((0.0, ~0.5), (0.5, ~0.5))]
  val ref3 = [
    ((0.75, 0.5), (0.7686335646933927, 0.3812796346521781)),
    ((~0.75, 0.5), (~0.7686335646933927, 0.3812796346521781)),
    ((~0.75, ~0.5), (~0.7686335646933927, ~0.3812796346521781)),
    ((0.75, ~0.5), (0.7686335646933927, ~0.3812796346521781)),
    ((2.5, 1.5), (1.4078516262453895, ~1.705858641164467)),
    ((~2.5, 1.5), (~1.4078516262453895, ~1.705858641164467)),
    ((~2.5, ~1.5), (~1.4078516262453895, 1.705858641164467)),
    ((2.5, ~1.5), (1.4078516262453895, 1.705858641164467)),
    ((0.5, 0.0), (0.479425538604203, 0.0)),
    ((~0.5, 0.0), (~0.479425538604203, 0.0)),
    ((0.0, 0.5), (0.0, 0.5210953054937474)),
    ((0.0, ~0.5), (0.0, ~0.5210953054937474))]
  val ref4 = [
    ((0.75, 0.5), (0.8250713669946073, ~0.35519875789073846)),
    ((~0.75, 0.5), (0.8250713669946073, 0.35519875789073846)),
    ((~0.75, ~0.5), (0.8250713669946073, ~0.35519875789073846)),
    ((0.75, ~0.5), (0.8250713669946073, 0.35519875789073846)),
    ((2.5, 1.5), (~1.8846179444033464, ~1.2743144408870997)),
    ((~2.5, 1.5), (~1.8846179444033464, 1.2743144408870997)),
    ((~2.5, ~1.5), (~1.8846179444033464, ~1.2743144408870997)),
    ((2.5, ~1.5), (~1.8846179444033464, 1.2743144408870997)),
    ((0.5, 0.0), (0.8775825618903728, 0.0)),
    ((~0.5, 0.0), (0.8775825618903728, 0.0)),
    ((0.0, 0.5), (1.1276259652063807, 0.0)),
    ((0.0, ~0.5), (1.1276259652063807, 0.0))]
  val ref5 = [
    ((0.75, 0.5), (0.6180963948062022, 0.7282118012804724)),
    ((~0.75, 0.5), (~0.6180963948062022, 0.7282118012804724)),
    ((~0.75, ~0.5), (~0.6180963948062022, ~0.7282118012804724)),
    ((0.75, ~0.5), (0.6180963948062022, ~0.7282118012804724)),
    ((2.5, 1.5), (~0.09263783626841987, 0.967786802152774)),
    ((~2.5, 1.5), (0.09263783626841987, 0.967786802152774)),
    ((~2.5, ~1.5), (0.09263783626841987, ~0.967786802152774)),
    ((2.5, ~1.5), (~0.09263783626841987, ~0.967786802152774)),
    ((0.5, 0.0), (0.5463024898437905, 0.0)),
    ((~0.5, 0.0), (~0.5463024898437905, 0.0)),
    ((0.0, 0.5), (0.0, 0.46211715726000974)),
    ((0.0, ~0.5), (0.0, ~0.46211715726000974))]
  val ref6 = [
    ((0.75, 0.5), (0.7216508242975646, 0.620704231078055)),
    ((~0.75, 0.5), (~0.7216508242975646, 0.620704231078055)),
    ((~0.75, ~0.5), (~0.7216508242975646, ~0.620704231078055)),
    ((0.75, ~0.5), (0.7216508242975646, ~0.620704231078055)),
    ((2.5, 1.5), (0.42797453450615125, 6.116928012369312)),
    ((~2.5, 1.5), (~0.42797453450615125, 6.116928012369312)),
    ((~2.5, ~1.5), (~0.42797453450615125, ~6.116928012369312)),
    ((2.5, ~1.5), (0.42797453450615125, ~6.116928012369312)),
    ((0.5, 0.0), (0.5210953054937474, 0.0)),
    ((~0.5, 0.0), (~0.5210953054937474, 0.0)),
    ((0.0, 0.5), (0.0, 0.479425538604203)),
    ((0.0, ~0.5), (0.0, ~0.479425538604203))]
  val ref7 = [
    ((0.75, 0.5), (1.136191473803348, 0.3942396421115833)),
    ((~0.75, 0.5), (1.136191473803348, ~0.3942396421115833)),
    ((~0.75, ~0.5), (1.136191473803348, 0.3942396421115833)),
    ((0.75, ~0.5), (1.136191473803348, ~0.3942396421115833)),
    ((2.5, 1.5), (0.4337809976077031, 6.035048637766573)),
    ((~2.5, 1.5), (0.4337809976077031, ~6.035048637766573)),
    ((~2.5, ~1.5), (0.4337809976077031, 6.035048637766573)),
    ((2.5, ~1.5), (0.4337809976077031, ~6.035048637766573)),
    ((0.5, 0.0), (1.1276259652063807, 0.0)),
    ((~0.5, 0.0), (1.1276259652063807, 0.0)),
    ((0.0, 0.5), (0.8775825618903728, 0.0)),
    ((0.0, ~0.5), (0.8775825618903728, 0.0))]
  val ref8 = [
    ((0.75, 0.5), (0.736084170551191, 0.2908934618296181)),
    ((~0.75, 0.5), (~0.736084170551191, 0.2908934618296181)),
    ((~0.75, ~0.5), (~0.736084170551191, ~0.2908934618296181)),
    ((0.75, ~0.5), (0.736084170551191, ~0.2908934618296181)),
    ((2.5, 1.5), (1.0134287782038935, 0.001927343523745636)),
    ((~2.5, 1.5), (~1.0134287782038935, 0.001927343523745636)),
    ((~2.5, ~1.5), (~1.0134287782038935, ~0.001927343523745636)),
    ((2.5, ~1.5), (1.0134287782038935, ~0.001927343523745636)),
    ((0.5, 0.0), (0.46211715726000974, 0.0)),
    ((~0.5, 0.0), (~0.46211715726000974, 0.0)),
    ((0.0, 0.5), (0.0, 0.5463024898437905)),
    ((0.0, ~0.5), (0.0, ~0.5463024898437905))]
  val ref9 = [
    ((0.75, 0.5), (0.6822039655834323, 0.6063349998873513)),
    ((~0.75, 0.5), (~0.6822039655834323, 0.6063349998873513)),
    ((~0.75, ~0.5), (~0.6822039655834323, ~0.6063349998873513)),
    ((0.75, ~0.5), (0.6822039655834323, ~0.6063349998873513)),
    ((2.5, 1.5), (1.0033627117332509, 1.750148761317515)),
    ((~2.5, 1.5), (~1.0033627117332509, 1.750148761317515)),
    ((~2.5, ~1.5), (~1.0033627117332509, ~1.750148761317515)),
    ((2.5, ~1.5), (1.0033627117332509, ~1.750148761317515)),
    ((0.5, 0.0), (0.5235987755982989, 0.0)),
    ((~0.5, 0.0), (~0.5235987755982989, 0.0)),
    ((0.0, 0.5), (0.0, 0.48121182505960347)),
    ((0.0, ~0.5), (0.0, ~0.48121182505960347))]
  val ref10 = [
    ((0.75, 0.5), (0.8885923612114643, ~0.6063349998873513)),
    ((~0.75, 0.5), (2.2530002923783288, ~0.6063349998873513)),
    ((~0.75, ~0.5), (2.2530002923783288, 0.6063349998873513)),
    ((0.75, ~0.5), (0.8885923612114643, 0.6063349998873513)),
    ((2.5, 1.5), (0.5674336150616459, ~1.750148761317515)),
    ((~2.5, 1.5), (2.574159038528147, ~1.750148761317515)),
    ((~2.5, ~1.5), (2.574159038528147, 1.750148761317515)),
    ((2.5, ~1.5), (0.5674336150616459, 1.750148761317515)),
    ((0.5, 0.0), (1.0471975511965979, 0.0)),
    ((~0.5, 0.0), (2.0943951023931957, 0.0)),
    ((0.0, 0.5), (1.5707963267948966, ~0.48121182505960347)),
    ((0.0, ~0.5), (1.5707963267948966, 0.48121182505960347))]
  val ref11 = [
    ((0.75, 0.5), (0.7232206661240675, 0.3104282830771958)),
    ((~0.75, 0.5), (~0.7232206661240675, 0.3104282830771958)),
    ((~0.75, ~0.5), (~0.7232206661240675, ~0.3104282830771958)),
    ((0.75, ~0.5), (0.7232206661240675, ~0.3104282830771958)),
    ((2.5, 1.5), (1.2767950250211129, 0.163481616851666)),
    ((~2.5, 1.5), (~1.2767950250211129, 0.163481616851666)),
    ((~2.5, ~1.5), (~1.2767950250211129, ~0.163481616851666)),
    ((2.5, ~1.5), (1.2767950250211129, ~0.163481616851666)),
    ((0.5, 0.0), (0.4636476090008061, 0.0)),
    ((~0.5, 0.0), (~0.4636476090008061, 0.0)),
    ((0.0, 0.5), (0.0, 0.5493061443340549)),
    ((0.0, ~0.5), (0.0, ~0.5493061443340549))]
  val ref12 = [
    ((0.75, 0.5), (0.7433204263252785, 0.39827787353830835)),
    ((~0.75, 0.5), (~0.7433204263252785, 0.39827787353830835)),
    ((~0.75, ~0.5), (~0.7433204263252785, ~0.39827787353830835)),
    ((0.75, ~0.5), (0.7433204263252785, ~0.39827787353830835)),
    ((2.5, 1.5), (1.7776623775066447, 0.5155484357349067)),
    ((~2.5, 1.5), (~1.7776623775066447, 0.5155484357349067)),
    ((~2.5, ~1.5), (~1.7776623775066447, ~0.5155484357349067)),
    ((2.5, ~1.5), (1.7776623775066447, ~0.5155484357349067)),
    ((0.5, 0.0), (0.48121182505960347, 0.0)),
    ((~0.5, 0.0), (~0.48121182505960347, 0.0)),
    ((0.0, 0.5), (0.0, 0.5235987755982989)),
    ((0.0, ~0.5), (0.0, ~0.5235987755982989))]
  val ref13 = [
    ((0.75, 0.5), (0.6063349998873513, 0.8885923612114643)),
    ((~0.75, 0.5), (0.6063349998873513, 2.2530002923783288)),
    ((~0.75, ~0.5), (0.6063349998873513, ~2.2530002923783288)),
    ((0.75, ~0.5), (0.6063349998873513, ~0.8885923612114643)),
    ((2.5, 1.5), (1.750148761317515, 0.5674336150616459)),
    ((~2.5, 1.5), (1.750148761317515, 2.574159038528147)),
    ((~2.5, ~1.5), (1.750148761317515, ~2.574159038528147)),
    ((2.5, ~1.5), (1.750148761317515, ~0.5674336150616459)),
    ((0.5, 0.0), (0.0, 1.0471975511965979)),
    ((~0.5, 0.0), (0.0, 2.0943951023931957)),
    ((0.0, 0.5), (0.48121182505960347, 1.5707963267948966)),
    ((0.0, ~0.5), (0.48121182505960347, ~1.5707963267948966))]
  val ref14 = [
    ((0.75, 0.5), (0.5902135002795054, 0.6927241883996009)),
    ((~0.75, 0.5), (~0.5902135002795054, 0.6927241883996009)),
    ((~0.75, ~0.5), (~0.5902135002795054, ~0.6927241883996009)),
    ((0.75, ~0.5), (0.5902135002795054, ~0.6927241883996009)),
    ((2.5, 1.5), (0.29251781316256364, 1.380543138238714)),
    ((~2.5, 1.5), (~0.29251781316256364, 1.380543138238714)),
    ((~2.5, ~1.5), (~0.29251781316256364, ~1.380543138238714)),
    ((2.5, ~1.5), (0.29251781316256364, ~1.380543138238714)),
    ((0.5, 0.0), (0.5493061443340549, 0.0)),
    ((~0.5, 0.0), (~0.5493061443340549, 0.0)),
    ((0.0, 0.5), (0.0, 0.4636476090008061)),
    ((0.0, ~0.5), (0.0, ~0.4636476090008061))]
  val ref15 = [
    ((0.75, 0.5), (1.8048484916683403, 0.8141836505186971)),
    ((~0.75, 0.5), (3.7775328418922536, 22.79477767961446)),
    ((~0.75, ~0.5), (0.016041757053950143, ~0.035560700591428775)),
    ((0.75, ~0.5), (0.4491226093796184, ~0.07442824978657785)),
    ((2.5, 1.5), (1.618808463504051, ~2.9389609034235806)),
    ((~2.5, 1.5), (44.07091316090798, ~1.6293724910713245)),
    ((~2.5, ~1.5), (~0.05790597339278829, ~0.031895177546081115)),
    ((2.5, ~1.5), (~0.03210331923946623, ~0.8683236044136022)),
    ((0.5, 0.0), (0.45788562228596513, 0.5388327726705147)),
    ((~0.5, 0.0), (~27.347929057681533, 23.239535807644767)),
    ((0.0, 0.5), (~0.40777611887504783, 5.0210286189925935)),
    ((0.0, ~0.5), (0.09892868914218059, 0.008034361077170748))]
  val ref16 = [
    ((0.75, 0.5), (1.02250867271701, 0.4401968423708048)),
    ((~0.75, 0.5), (1.02250867271701, ~0.4401968423708048)),
    ((~0.75, ~0.5), (1.02250867271701, 0.4401968423708048)),
    ((0.75, ~0.5), (1.02250867271701, ~0.4401968423708048)),
    ((2.5, 1.5), (~0.36413079358845946, 0.24621283587977155)),
    ((~2.5, 1.5), (~0.36413079358845946, ~0.24621283587977155)),
    ((~2.5, ~1.5), (~0.36413079358845946, 0.24621283587977155)),
    ((2.5, ~1.5), (~0.36413079358845946, ~0.24621283587977155)),
    ((0.5, 0.0), (1.139493927324549, 0.0)),
    ((~0.5, 0.0), (1.139493927324549, 0.0)),
    ((0.0, 0.5), (0.8868188839700739, 0.0)),
    ((0.0, ~0.5), (0.8868188839700739, 0.0))]
  val ref17 = [
    ((0.75, 0.5), (1.0440954839595082, ~0.5179221451575161)),
    ((~0.75, 0.5), (~1.0440954839595082, ~0.5179221451575161)),
    ((~0.75, ~0.5), (~1.0440954839595082, 0.5179221451575161)),
    ((0.75, ~0.5), (1.0440954839595082, 0.5179221451575161)),
    ((2.5, 1.5), (0.2877865195298137, 0.348703735534849)),
    ((~2.5, 1.5), (~0.2877865195298137, 0.348703735534849)),
    ((~2.5, ~1.5), (~0.2877865195298137, ~0.348703735534849)),
    ((2.5, ~1.5), (0.2877865195298137, ~0.348703735534849)),
    ((0.5, 0.0), (2.085829642933488, 0.0)),
    ((~0.5, 0.0), (~2.085829642933488, 0.0)),
    ((0.0, 0.5), (0.0, ~1.9190347513349437)),
    ((0.0, ~0.5), (0.0, 1.9190347513349437))]
  val ref18 = [
    ((0.75, 0.5), (0.677487985579311, ~0.798184151323638)),
    ((~0.75, 0.5), (~0.677487985579311, ~0.798184151323638)),
    ((~0.75, ~0.5), (~0.677487985579311, 0.798184151323638)),
    ((0.75, ~0.5), (0.677487985579311, 0.798184151323638)),
    ((2.5, 1.5), (~0.09800943307993693, ~1.0239038349989342)),
    ((~2.5, 1.5), (0.09800943307993693, ~1.0239038349989342)),
    ((~2.5, ~1.5), (0.09800943307993693, 1.0239038349989342)),
    ((2.5, ~1.5), (~0.09800943307993693, 1.0239038349989342)),
    ((0.5, 0.0), (1.830487721712452, 0.0)),
    ((~0.5, 0.0), (~1.830487721712452, 0.0)),
    ((0.0, 0.5), (0.0, ~2.163953413738653)),
    ((0.0, ~0.5), (0.0, 2.163953413738653))]
  val ref19 = [
    ((0.75, 0.5), (~0.04508831517454401, 0.25536628606545403)),
    ((~0.75, 0.5), (~0.04508831517454401, 1.1090100677763872)),
    ((~0.75, ~0.5), (~0.04508831517454401, ~1.1090100677763872)),
    ((0.75, ~0.5), (~0.04508831517454401, ~0.25536628606545403)),
    ((2.5, 1.5), (0.46470946285714637, 0.23470120688042762)),
    ((~2.5, 1.5), (0.46470946285714637, 1.1296751469614137)),
    ((~2.5, ~1.5), (0.46470946285714637, ~1.1296751469614137)),
    ((2.5, ~1.5), (0.46470946285714637, ~0.23470120688042762)),
    ((0.5, 0.0), (~0.3010299956639812, 0.0)),
    ((~0.5, 0.0), (~0.3010299956639812, 1.3643763538418414)),
    ((0.0, 0.5), (~0.3010299956639812, 0.6821881769209207)),
    ((0.0, ~0.5), (~0.3010299956639812, ~0.6821881769209207))]
  val ref20 = [
    ((0.75, 0.5), (~0.1497801409294539, 0.8483084401678749)),
    ((~0.75, 0.5), (~0.1497801409294539, 3.684051701659319)),
    ((~0.75, ~0.5), (~0.1497801409294539, ~3.684051701659319)),
    ((0.75, ~0.5), (~0.1497801409294539, ~0.8483084401678749)),
    ((2.5, 1.5), (1.5437314206251698, 0.7796605330400636)),
    ((~2.5, 1.5), (1.5437314206251698, 3.7526996087871303)),
    ((~2.5, ~1.5), (1.5437314206251698, ~3.7526996087871303)),
    ((2.5, ~1.5), (1.5437314206251698, ~0.7796605330400636)),
    ((0.5, 0.0), (~1.0, 0.0)),
    ((~0.5, 0.0), (~1.0, 4.532360141827194)),
    ((0.0, 0.5), (~1.0, 2.266180070913597)),
    ((0.0, ~0.5), (~1.0, ~2.266180070913597))]
  val ref21 = [
    ((0.75, 0.5), (0.8578422981009126, 1.0149438731896383)),
    ((~0.75, 0.5), (~0.5854593504942165, 0.22646458896647165)),
    ((~0.75, ~0.5), (~0.5854593504942165, ~0.22646458896647165)),
    ((0.75, ~0.5), (0.8578422981009126, ~1.0149438731896383)),
    ((2.5, 1.5), (~0.13824446788614564, 12.151976650135886)),
    ((~2.5, 1.5), (~0.9941935368984481, 0.08187937460273975)),
    ((~2.5, ~1.5), (~0.9941935368984481, ~0.08187937460273975)),
    ((2.5, ~1.5), (~0.13824446788614564, ~12.151976650135886)),
    ((0.5, 0.0), (0.6487212707001282, 0.0)),
    ((~0.5, 0.0), (~0.3934693402873666, 0.0)),
    ((0.0, 0.5), (~0.12241743810962728, 0.479425538604203)),
    ((0.0, ~0.5), (~0.12241743810962728, ~0.479425538604203))]
  val ref22 = [
    ((0.75, 0.5), (0.5988515956561703, 0.27829965900511133)),
    ((~0.75, 0.5), (~0.5815754049028404, 1.1071487177940904)),
    ((~0.75, ~0.5), (~0.5815754049028404, ~1.1071487177940904)),
    ((0.75, ~0.5), (0.5988515956561703, ~0.27829965900511133)),
    ((2.5, 1.5), (1.3370743247132644, 0.40489178628508343)),
    ((~2.5, 1.5), (0.7520386983881371, 2.356194490192345)),
    ((~2.5, ~1.5), (0.7520386983881371, ~2.356194490192345)),
    ((2.5, ~1.5), (1.3370743247132644, ~0.40489178628508343)),
    ((0.5, 0.0), (0.4054651081081644, 0.0)),
    ((~0.5, 0.0), (~0.6931471805599453, 0.0)),
    ((0.0, 0.5), (0.11157177565710488, 0.4636476090008061)),
    ((0.0, ~0.5), (0.11157177565710488, ~0.4636476090008061))]
  val ref23 = [
    ((0.75, 0.5), (0.618412255474356, ~1.0274884751106832)),
    ((~0.75, 0.5), (~0.2892605689270044, 1.163827567756574)),
    ((~0.75, ~0.5), (~0.2892605689270044, ~1.163827567756574)),
    ((0.75, ~0.5), (0.618412255474356, 1.0274884751106832)),
    ((2.5, 1.5), (0.08995471942344188, ~0.12466371156760779)),
    ((~2.5, 1.5), (~0.024542963713290313, 0.1517581479213883)),
    ((~2.5, ~1.5), (~0.024542963713290313, ~0.1517581479213883)),
    ((2.5, ~1.5), (0.08995471942344188, 0.12466371156760779)),
    ((0.5, 0.0), (3.363585661014858, 0.0)),
    ((~0.5, 0.0), (2.378414230005442, 2.378414230005442)),
    ((0.0, 0.5), (~3.1075479480600747, ~1.2871885058111652)),
    ((0.0, ~0.5), (~3.1075479480600747, 1.2871885058111652))]
  val ref24 = [
    ((0.75, 0.5), (0.9726851115393074, 0.11491853463396712)),
    ((~0.75, 0.5), (0.8544662052836987, 0.4787589161997188)),
    ((~0.75, ~0.5), (0.8544662052836987, ~0.4787589161997188)),
    ((0.75, ~0.5), (0.9726851115393074, ~0.11491853463396712)),
    ((2.5, 1.5), (1.231402967548864, 0.13361554564032585)),
    ((~2.5, 1.5), (1.0747631748751683, 0.6157032568187042)),
    ((~2.5, ~1.5), (1.0747631748751683, ~0.6157032568187042)),
    ((2.5, ~1.5), (1.231402967548864, ~0.13361554564032585)),
    ((0.5, 0.0), (0.8705505632961241, 0.0)),
    ((~0.5, 0.0), (0.7042902001692478, 0.5116967824803669)),
    ((0.0, 0.5), (0.8279427859871954, 0.2690149185211857)),
    ((0.0, ~0.5), (0.8279427859871954, ~0.2690149185211857))]
  fun referenceTests () =
    let
      val () = Harness.section "Reference values (mpmath / cmath)"
      val () = refTable 1E~12 "exp" C.exp ref0
      val () = refTable 1E~12 "ln" C.ln ref1
      val () = refTable 1E~12 "sqrt" C.sqrt ref2
      val () = refTable 1E~12 "sin" C.sin ref3
      val () = refTable 1E~12 "cos" C.cos ref4
      val () = refTable 1E~12 "tan" C.tan ref5
      val () = refTable 1E~12 "sinh" C.sinh ref6
      val () = refTable 1E~12 "cosh" C.cosh ref7
      val () = refTable 1E~12 "tanh" C.tanh ref8
      val () = refTable 1E~12 "asin" C.asin ref9
      val () = refTable 1E~12 "acos" C.acos ref10
      val () = refTable 1E~12 "atan" C.atan ref11
      val () = refTable 1E~12 "asinh" C.asinh ref12
      val () = refTable 1E~12 "acosh" C.acosh ref13
      val () = refTable 1E~12 "atanh" C.atanh ref14
      val () = refTable 1E~12 "pow(z, 0.5 - 1.25i)" (fn z => C.pow (z, C.complex (0.5, ~1.25))) ref15
      val () = refTable 1E~12 "sec" C.sec ref16
      val () = refTable 1E~12 "csc" C.csc ref17
      val () = refTable 1E~12 "cot" C.cot ref18
      val () = refTable 1E~12 "log10" C.log10 ref19
      val () = refTable 1E~12 "log2" C.log2 ref20
      val () = refTable 1E~12 "expm1" C.expm1 ref21
      val () = refTable 1E~12 "log1p" C.log1p ref22
      val () = refTable 1E~12 "powReal(z, -1.75)" (fn z => C.powReal (z, ~1.75)) ref23
      val () = refTable 1E~12 "nthRoot(z, 5)" (fn z => C.nthRoot (z, 5)) ref24
    in () end

  fun accuracyTests () =
    let
      val () = Harness.section "expm1, log1p, sec, csc, cot: small and far arguments"
      val () = refTable 1E~12 "expm1" C.expm1 [
        ((1E~10, 2E~10), (9.9999999985E~11, 2.0000000002000002E~10)),
        ((~3E~17, 1E~18), (~3E~17, 1E~18)),
        ((1E~05, ~1E~05), (9.999999999666666E~06, ~1.0000100000333334E~05)),
        ((~0.25, 0.1), (~0.22508997692216398, 0.0777503430612436)),
        ((1E~200, ~1E~200), (1E~200, ~1E~200)),
        ((0.0, 1E~08), (~5E~17, 1E~08)),
        ((~1E~09, 0.0), (~9.999999995E~10, 0.0)),
        ((0.3, 0.45), (0.21547645186705167, 0.5871420572120445)),
        ((5.0, 3.0), (~147.92791390831894, 20.944066208745966)),
        ((~40.0, 2.0), (~1.0, 3.863017592580577E~18)),
        ((700.0, 1.0), (5.4799191785870425E303, 8.534468459216007E303))]
      val () = refTable 1E~12 "log1p" C.log1p [
        ((1E~10, 2E~10), (1.00000000015E~10, 1.9999999998E~10)),
        ((~3E~17, 1E~18), (~3E~17, 1E~18)),
        ((1E~05, ~1E~05), (9.999999999333344E~06, ~9.999900000666668E~06)),
        ((~0.25, 0.1), (~0.27887127177687115, 0.13255153229667402)),
        ((1E~200, ~1E~200), (1E~200, ~1E~200)),
        ((0.0, 1E~08), (5E~17, 1E~08)),
        ((~1E~09, 0.0), (~1.0000000005000001E~09, 0.0)),
        ((0.3, 0.45), (0.3189493531647334, 0.33324430111167275)),
        ((~0.999, 0.0001), (~6.902780113555552, 0.09966865249116194)),
        ((~2.0, 0.001), (4.999997500001667E~07, 3.1405926539231266)),
        ((1E20, 1E20), (46.39827545016089, 0.7853981633974483)),
        ((~0.5, 0.5), (~0.34657359027997264, 0.7853981633974483))]
      val () = refTable 1E~12 "sec" C.sec [
        ((0.7, 19.5), (5.198277184082199E~09, 4.378448470578772E~09)),
        ((0.7, 20.5), (1.912339305534418E~09, 1.610741176554475E~09)),
        ((~2.0, 30.0), (~7.788290392167435E~14, ~1.7017724973542533E~13)),
        ((1.0, ~30.0), (1.0111890535018027E~13, ~1.5748336430101867E~13)),
        ((2.5, ~25.0), (~2.2252475120980265E~11, ~1.662309508412081E~11))]
      val () = refTable 1E~12 "csc" C.csc [
        ((0.7, 19.5), (4.378448470578772E~09, ~5.198277184082199E~09)),
        ((0.7, 20.5), (1.610741176554475E~09, ~1.912339305534418E~09)),
        ((~2.0, 30.0), (~1.7017724973542533E~13, 7.788290392167435E~14)),
        ((1.0, ~30.0), (1.5748336430101867E~13, 1.0111890535018027E~13)),
        ((2.5, ~25.0), (1.662309508412081E~11, ~2.2252475120980265E~11))]
      val () = refTable 1E~12 "cot" C.cot [
        ((0.7, 19.5), (2.276038878628923E~17, ~1.0)),
        ((0.7, 20.5), (3.0802836629678763E~18, ~1.0)),
        ((~2.0, 30.0), (1.3253898390798914E~26, ~1.0)),
        ((1.0, ~30.0), (1.5924545408982667E~26, 1.0)),
        ((2.5, ~25.0), (~3.699050097930877E~22, 1.0))]
    in () end

  (* Expected strings: CPython %.nf / %.ne / %.ng / repr of the same doubles
     (correctly rounded), rewritten into this library's layout. *)
  val fmtCases = [
    ("1 + 2i", (1.0, 2.0),
     ["1.000000 + 2.000000i",
      "1 + 2i",
      "1.00 + 2.00i",
      "1.00000000000000000000 + 2.00000000000000000000i",
      "1.000000E0 + 2.000000E0i",
      "1E0 + 2E0i",
      "1.000E0 + 2.000E0i",
      "1.0000000000000000000000000E0 + 2.0000000000000000000000000E0i",
      "1 + 2i",
      "1 + 2i",
      "1 + 2i",
      "1 + 2i",
      "0.1E1 + 0.2E1i"]),
    ("negative zero, -1E-9", (~0.0, ~1E~9),
     ["0.000000 + 0.000000i",
      "0 + 0i",
      "0.00 + 0.00i",
      "0.00000000000000000000 - 0.00000000100000000000i",
      "0.000000E0 - 1.000000E-9i",
      "0E0 - 1E-9i",
      "0.000E0 - 1.000E-9i",
      "0.0000000000000000000000000E0 - 1.0000000000000000622815915E-9i",
      "0 - 1E-9i",
      "0 - 1E-9i",
      "0 - 1E-9i",
      "0 - 1.0000000000000001E-9i",
      "-0.0 - 0.1E-8i"]),
    ("123456.789 - 0.000012345i", (123456.789, ~0.000012345),
     ["123456.789000 - 0.000012i",
      "123457 + 0i",
      "123456.79 + 0.00i",
      "123456.78900000000430736691 - 0.00001234500000000000i",
      "1.234568E5 - 1.234500E-5i",
      "1E5 - 1E-5i",
      "1.235E5 - 1.234E-5i",
      "1.2345678900000000430736691E5 - 1.2344999999999999541950603E-5i",
      "123456.789 - 1.2345E-5i",
      "1E5 - 1E-5i",
      "1.23E5 - 1.23E-5i",
      "123456.789 - 1.2345E-5i",
      "0.123456789E6 - 0.12345E-4i"]),
    ("1E20 + 1E-20i", (1E20, 1E~20),
     ["100000000000000000000.000000 + 0.000000i",
      "100000000000000000000 + 0i",
      "100000000000000000000.00 + 0.00i",
      "100000000000000000000.00000000000000000000 + 0.00000000000000000001i",
      "1.000000E20 + 1.000000E-20i",
      "1E20 + 1E-20i",
      "1.000E20 + 1.000E-20i",
      "1.0000000000000000000000000E20 + 9.9999999999999994515327145E-21i",
      "1E20 + 1E-20i",
      "1E20 + 1E-20i",
      "1E20 + 1E-20i",
      "1E20 + 9.9999999999999995E-21i",
      "0.1E21 + 0.1E-19i"]),
    ("0.1 + i/3", (0.1, 1.0 / 3.0),
     ["0.100000 + 0.333333i",
      "0 + 0i",
      "0.10 + 0.33i",
      "0.10000000000000000555 + 0.33333333333333331483i",
      "1.000000E-1 + 3.333333E-1i",
      "1E-1 + 3E-1i",
      "1.000E-1 + 3.333E-1i",
      "1.0000000000000000555111512E-1 + 3.3333333333333331482961626E-1i",
      "0.1 + 0.333333333333i",
      "0.1 + 0.3i",
      "0.1 + 0.333i",
      "0.10000000000000001 + 0.33333333333333331i",
      "0.1 + 0.3333333333333333i"]),
    ("ties 2.5, 0.5", (2.5, 0.5),
     ["2.500000 + 0.500000i",
      "2 + 0i",
      "2.50 + 0.50i",
      "2.50000000000000000000 + 0.50000000000000000000i",
      "2.500000E0 + 5.000000E-1i",
      "2E0 + 5E-1i",
      "2.500E0 + 5.000E-1i",
      "2.5000000000000000000000000E0 + 5.0000000000000000000000000E-1i",
      "2.5 + 0.5i",
      "2 + 0.5i",
      "2.5 + 0.5i",
      "2.5 + 0.5i",
      "0.25E1 + 0.5i"]),
    ("ties 0.125, -0.375", (0.125, ~0.375),
     ["0.125000 - 0.375000i",
      "0 + 0i",
      "0.12 - 0.38i",
      "0.12500000000000000000 - 0.37500000000000000000i",
      "1.250000E-1 - 3.750000E-1i",
      "1E-1 - 4E-1i",
      "1.250E-1 - 3.750E-1i",
      "1.2500000000000000000000000E-1 - 3.7500000000000000000000000E-1i",
      "0.125 - 0.375i",
      "0.1 - 0.4i",
      "0.125 - 0.375i",
      "0.125 - 0.375i",
      "0.125 - 0.375i"]),
    ("1E22 + 1E23i", (1E22, 1E23),
     ["10000000000000000000000.000000 + 99999999999999991611392.000000i",
      "10000000000000000000000 + 99999999999999991611392i",
      "10000000000000000000000.00 + 99999999999999991611392.00i",
      "10000000000000000000000.00000000000000000000 + 99999999999999991611392.00000000000000000000i",
      "1.000000E22 + 1.000000E23i",
      "1E22 + 1E23i",
      "1.000E22 + 1.000E23i",
      "1.0000000000000000000000000E22 + 9.9999999999999991611392000E22i",
      "1E22 + 1E23i",
      "1E22 + 1E23i",
      "1E22 + 1E23i",
      "1E22 + 9.9999999999999992E22i",
      "0.1E23 + 0.1E24i"]),
    ("carries 999999.5, 9.9996", (999999.5, 9.9996),
     ["999999.500000 + 9.999600i",
      "1000000 + 10i",
      "999999.50 + 10.00i",
      "999999.50000000000000000000 + 9.99959999999999915588i",
      "9.999995E5 + 9.999600E0i",
      "1E6 + 1E1i",
      "1.000E6 + 1.000E1i",
      "9.9999950000000000000000000E5 + 9.9995999999999991558752299E0i",
      "999999.5 + 9.9996i",
      "1E6 + 1E1i",
      "1E6 + 10i",
      "999999.5 + 9.9995999999999992i",
      "0.9999995E6 + 0.99996E1i"]),
    ("0.0001, 123456789012", (0.0001, 123456789012.0),
     ["0.000100 + 123456789012.000000i",
      "0 + 123456789012i",
      "0.00 + 123456789012.00i",
      "0.00010000000000000000 + 123456789012.00000000000000000000i",
      "1.000000E-4 + 1.234568E11i",
      "1E-4 + 1E11i",
      "1.000E-4 + 1.235E11i",
      "1.0000000000000000479217360E-4 + 1.2345678901200000000000000E11i",
      "0.0001 + 123456789012i",
      "0.0001 + 1E11i",
      "0.0001 + 1.23E11i",
      "0.0001 + 123456789012i",
      "0.1E-3 + 0.123456789012E12i"]),
    ("9.995, -0.00001", (9.995, ~0.00001),
     ["9.995000 - 0.000010i",
      "10 + 0i",
      "9.99 + 0.00i",
      "9.99499999999999921840 - 0.00001000000000000000i",
      "9.995000E0 - 1.000000E-5i",
      "1E1 - 1E-5i",
      "9.995E0 - 1.000E-5i",
      "9.9949999999999992184029907E0 - 1.0000000000000000818030539E-5i",
      "9.995 - 1E-5i",
      "1E1 - 1E-5i",
      "9.99 - 1E-5i",
      "9.9949999999999992 - 1.0000000000000001E-5i",
      "0.9995E1 - 0.1E-4i"]),
    ("smallest and largest real", (Real.minPos, Real.maxFinite),
     ["0.000000 + 179769313486231570814527423731704356798070567525844996598917476803157260780028538760589558632766878171540458953514382464234321326889464182768467546703537516986049910576551282076245490090389328944075868508455133942304583236903222948165808559332123348274797826204144723168738177180919299881250404026184124858368.000000i",
      "0 + 179769313486231570814527423731704356798070567525844996598917476803157260780028538760589558632766878171540458953514382464234321326889464182768467546703537516986049910576551282076245490090389328944075868508455133942304583236903222948165808559332123348274797826204144723168738177180919299881250404026184124858368i",
      "0.00 + 179769313486231570814527423731704356798070567525844996598917476803157260780028538760589558632766878171540458953514382464234321326889464182768467546703537516986049910576551282076245490090389328944075868508455133942304583236903222948165808559332123348274797826204144723168738177180919299881250404026184124858368.00i",
      "0.00000000000000000000 + 179769313486231570814527423731704356798070567525844996598917476803157260780028538760589558632766878171540458953514382464234321326889464182768467546703537516986049910576551282076245490090389328944075868508455133942304583236903222948165808559332123348274797826204144723168738177180919299881250404026184124858368.00000000000000000000i",
      "4.940656E-324 + 1.797693E308i",
      "5E-324 + 2E308i",
      "4.941E-324 + 1.798E308i",
      "4.9406564584124654417656879E-324 + 1.7976931348623157081452742E308i",
      "4.94065645841E-324 + 1.79769313486E308i",
      "5E-324 + 2E308i",
      "4.94E-324 + 1.8E308i",
      "4.9406564584124654E-324 + 1.7976931348623157E308i",
      "0.5E-323 + 0.17976931348623157E309i"]),
    ("smallest normal, -pi", (Real.minNormalPos, ~ Math.pi),
     ["0.000000 - 3.141593i",
      "0 - 3i",
      "0.00 - 3.14i",
      "0.00000000000000000000 - 3.14159265358979311600i",
      "2.225074E-308 - 3.141593E0i",
      "2E-308 - 3E0i",
      "2.225E-308 - 3.142E0i",
      "2.2250738585072013830902327E-308 - 3.1415926535897931159979635E0i",
      "2.22507385851E-308 - 3.14159265359i",
      "2E-308 - 3i",
      "2.23E-308 - 3.14i",
      "2.2250738585072014E-308 - 3.1415926535897931i",
      "0.22250738585072014E-307 - 0.3141592653589793E1i"]),
    ("nan, -inf", (Real.posInf - Real.posInf, Real.negInf),
     ["nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi",
      "nan - infi"]),
    ("inf, 0", (Real.posInf, 0.0),
     ["inf + 0.000000i",
      "inf + 0i",
      "inf + 0.00i",
      "inf + 0.00000000000000000000i",
      "inf + 0.000000E0i",
      "inf + 0E0i",
      "inf + 0.000E0i",
      "inf + 0.0000000000000000000000000E0i",
      "inf + 0i",
      "inf + 0i",
      "inf + 0i",
      "inf + 0i",
      "inf + 0.0i"])]
  val fmtSpecs = [
    ("FIX NONE", StringCvt.FIX NONE),
    ("FIX 0", StringCvt.FIX (SOME 0)),
    ("FIX 2", StringCvt.FIX (SOME 2)),
    ("FIX 20", StringCvt.FIX (SOME 20)),
    ("SCI NONE", StringCvt.SCI NONE),
    ("SCI 0", StringCvt.SCI (SOME 0)),
    ("SCI 3", StringCvt.SCI (SOME 3)),
    ("SCI 25", StringCvt.SCI (SOME 25)),
    ("GEN NONE", StringCvt.GEN NONE),
    ("GEN 1", StringCvt.GEN (SOME 1)),
    ("GEN 3", StringCvt.GEN (SOME 3)),
    ("GEN 17", StringCvt.GEN (SOME 17)),
    ("EXACT", StringCvt.EXACT)]
  (* Decimal strings and the double CPython reads them as (correctly rounded),
     printed in the EXACT layout. *)
  val decimalCases = [
    ("0.1", "0.1 + 0.0i"),
    ("0.3", "0.3 + 0.0i"),
    ("1e23", "0.1E24 + 0.0i"),
    ("8.41e21", "0.841E22 + 0.0i"),
    ("5e-324", "0.5E-323 + 0.0i"),
    ("4.9406564584124654e-324", "0.5E-323 + 0.0i"),
    ("2.4703282292062327e-324", "0.0 + 0.0i"),
    ("2.4703282292062328e-324", "0.5E-323 + 0.0i"),
    ("2.2250738585072011e-308", "0.2225073858507201E-307 + 0.0i"),
    ("2.2250738585072014e-308", "0.22250738585072014E-307 + 0.0i"),
    ("1.7976931348623157e308", "0.17976931348623157E309 + 0.0i"),
    ("1.7976931348623158e308", "0.17976931348623157E309 + 0.0i"),
    ("9007199254740993", "0.9007199254740992E16 + 0.0i"),
    ("9007199254740995", "0.9007199254740996E16 + 0.0i"),
    ("9007199254740993.0000000000000000000000000001", "0.9007199254740994E16 + 0.0i"),
    ("0.30000000000000004", "0.30000000000000004 + 0.0i"),
    ("123456789012345678901234567890", "0.12345678901234568E30 + 0.0i"),
    ("0.000000000000000000000000000000000000000000000000000001", "0.1E-53 + 0.0i"),
    ("10000000000000000000000000000000000000000", "0.1E41 + 0.0i"),
    ("0.00000000000000000000000000000000000000001", "0.1E-40 + 0.0i"),
    ("6.02214076e23", "0.602214076E24 + 0.0i"),
    ("1.602176634E-19", "0.1602176634E-18 + 0.0i"),
    ("3.141592653589793238462643383279502884197", "0.3141592653589793E1 + 0.0i"),
    ("4.35", "0.435E1 + 0.0i"),
    ("0.000001", "0.1E-5 + 0.0i"),
    ("100", "0.1E3 + 0.0i"),
    ("1.0e0", "0.1E1 + 0.0i"),
    ("1e-320", "0.1E-319 + 0.0i"),
    ("3e-310", "0.3E-309 + 0.0i"),
    ("179769313486231570000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000", "0.17976931348623157E309 + 0.0i"),
    ("0.407409432e-203", "0.407409432E-203 + 0.0i"),
    ("0.588935818e-183", "0.588935818E-183 + 0.0i"),
    ("22806235550.94330e-269", "0.228062355509433E-258 + 0.0i"),
    ("43.9904701e210", "0.439904701E212 + 0.0i"),
    ("73007.182e147", "0.73007182E152 + 0.0i"),
    ("5.0e-152", "0.5E-151 + 0.0i"),
    ("942.8417927e-329", "0.0 + 0.0i"),
    ("1.0e9", "0.1E10 + 0.0i"),
    ("97736.0492036703830e149", "0.9773604920367039E154 + 0.0i"),
    ("53.04652194e162", "0.5304652194E164 + 0.0i"),
    ("0983149267079.261404809e-34", "0.9831492670792614E-22 + 0.0i"),
    ("0.2541e-144", "0.2541E-144 + 0.0i"),
    ("41.0e-31", "0.41E-29 + 0.0i"),
    ("578233231568.91e115", "0.57823323156891E127 + 0.0i"),
    ("379.1885509681412545041e39", "0.3791885509681413E42 + 0.0i"),
    ("0.5e37", "0.5E37 + 0.0i"),
    ("6.0e-57", "0.6E-56 + 0.0i"),
    ("3875893639517.1e-30", "0.38758936395171E-17 + 0.0i"),
    ("64483.2e-71", "0.644832E-66 + 0.0i"),
    ("0.752e-243", "0.752E-243 + 0.0i"),
    ("0.241920769658142708e-315", "0.24192077E-315 + 0.0i"),
    ("7908107056387417.65e236", "0.7908107056387418E252 + 0.0i"),
    ("728548373776267898.1e91", "0.7285483737762679E109 + 0.0i"),
    ("513477288840749880040.0e60", "0.5134772888407498E81 + 0.0i"),
    ("51.7011510e75", "0.51701151E77 + 0.0i"),
    ("575393456211.32290163e-176", "0.5753934562113229E-164 + 0.0i"),
    ("549366.015378604410e263", "0.5493660153786044E269 + 0.0i"),
    ("97.662540698e259", "0.97662540698E261 + 0.0i"),
    ("554.55720037e-80", "0.55455720037E-77 + 0.0i"),
    ("878869.966e234", "0.878869966E240 + 0.0i")]

  (* ---- documentation fixes pinned as tests ---- *)
  fun docTests () =
    let
      val () = Harness.section "Documented edge cases"
      val () = Harness.check "arg (~1 + 0i) = pi"
                 (Real.== (C.arg (C.complex (~1.0, 0.0)), pi))
      val () = Harness.check "arg (conj (~1 + 0i)) = ~pi (negative zero)"
                 (Real.== (C.arg (C.conj (C.complex (~1.0, 0.0))), ~pi))
      val () = Harness.check "ln (~1 - 0i) = ~pi i"
                 (C.equal (C.ln (C.complex (~1.0, ~0.0)), C.complex (0.0, ~pi)))
      val () = Harness.check "nthRoots (0, 3) is three zeros"
                 (let val rs = C.nthRoots (C.zero, 3)
                  in length rs = 3 andalso List.all (fn w => C.equal (w, C.zero)) rs
                  end)
      val () = Harness.checkString "toString example from the signature"
                 ("1.000000 + 2.000000i", C.toString (C.complex (1.0, 2.0)))
      val () = Harness.checkString "toString example, negative imaginary part"
                 ("3.000000 - 4.000000i", C.toString (C.complex (3.0, ~4.0)))
      val () = Harness.check "nthRoots (z, ~1) raises exactly Domain"
                 (raisesDomain (fn () => C.nthRoots (C.one, ~1)))
      val () = Harness.check "nthRoots (z, 0) raises exactly Domain"
                 (raisesDomain (fn () => C.nthRoots (C.one, 0)))
    in () end

  (* ---- branch cuts: which side each cut belongs to ---- *)
  val halfPi = Math.pi / 2.0
  val k2 = 1.3169578969248166      (* acosh 2 *)
  val a2 = 1.4436354751788103      (* asinh 2 *)
  val t2 = 0.5493061443340549      (* atanh (1/2) *)

  (* (name, f, point on a cut, value there, direction of the continuous side).
     The value must not depend on the sign of the zero component, and a point
     1E~9 to the named side must be within 1E~7 of it. *)
  val cutCases =
    [("asin",  C.asin,  ( 2.0, 0.0), ( halfPi, ~k2), (0.0, ~1.0)),
     ("asin",  C.asin,  (~2.0, 0.0), (~halfPi,  k2), (0.0,  1.0)),
     ("acos",  C.acos,  ( 2.0, 0.0), (0.0,  k2),     (0.0, ~1.0)),
     ("acos",  C.acos,  (~2.0, 0.0), (Math.pi, ~k2), (0.0,  1.0)),
     ("atanh", C.atanh, ( 2.0, 0.0), ( t2, ~halfPi), (0.0, ~1.0)),
     ("atanh", C.atanh, (~2.0, 0.0), (~t2,  halfPi), (0.0,  1.0)),
     ("atan",  C.atan,  (0.0,  2.0), ( halfPi,  t2), ( 1.0, 0.0)),
     ("atan",  C.atan,  (0.0, ~2.0), (~halfPi, ~t2), (~1.0, 0.0)),
     ("asinh", C.asinh, (0.0,  2.0), ( k2,  halfPi), ( 1.0, 0.0)),
     ("asinh", C.asinh, (0.0, ~2.0), (~k2, ~halfPi), (~1.0, 0.0))]

  fun negZero x = if Real.== (x, 0.0) then ~0.0 else x

  fun cutTests () =
    let
      val () = Harness.section "Branch cuts: the side each cut belongs to"
      val () =
        List.app
          (fn (name, f, (a, b), w, (da, db)) =>
             let
               val label = name ^ " " ^ pt (a, b)
               val () = closeMod 1E~13 (label ^ " with +0.0")
                          (f (C.complex (a, b)), w)
               val () = closeMod 1E~13 (label ^ " with ~0.0")
                          (f (C.complex (negZero a, negZero b)), w)
             in
               closeMod 1E~7 (label ^ " continuous with its side")
                 (f (C.complex (a + 1E~9 * da, b + 1E~9 * db)), w)
             end)
          cutCases

      (* ln, sqrt, pow and acosh follow the sign of a zero imaginary part. *)
      val () = exactly "sqrt (~4 + 0i) = 2i"
                 (C.sqrt (C.complex (~4.0, 0.0)), (0.0, 2.0))
      val () = exactly "sqrt (~4 - 0i) = ~2i"
                 (C.sqrt (C.complex (~4.0, ~0.0)), (0.0, ~2.0))
      val () = closeMod 1E~13 "ln (~2 + 0i)"
                 (C.ln (C.complex (~2.0, 0.0)), (Math.ln 2.0, pi))
      val () = closeMod 1E~13 "ln (~2 - 0i)"
                 (C.ln (C.complex (~2.0, ~0.0)), (Math.ln 2.0, ~pi))
      val () = closeMod 1E~13 "acosh (~2 + 0i)"
                 (C.acosh (C.complex (~2.0, 0.0)), (k2, pi))
      val () = closeMod 1E~13 "acosh (~2 - 0i)"
                 (C.acosh (C.complex (~2.0, ~0.0)), (k2, ~pi))
      val () = closeMod 1E~13 "acosh (0.5 + 0i)"
                 (C.acosh (C.complex (0.5, 0.0)), (0.0, pi / 3.0))
      val () = closeMod 1E~13 "acosh (0.5 - 0i)"
                 (C.acosh (C.complex (0.5, ~0.0)), (0.0, ~pi / 3.0))
      val () = closeMod 1E~13 "pow (~4 + 0i, 0.5) = 2i"
                 (C.pow (C.complex (~4.0, 0.0), C.complex (0.5, 0.0)), (0.0, 2.0))
      val () = closeMod 1E~13 "pow (~4 - 0i, 0.5) = ~2i"
                 (C.pow (C.complex (~4.0, ~0.0), C.complex (0.5, 0.0)), (0.0, ~2.0))
      val () = closeMod 1E~7 "sqrt just above the cut"
                 (C.sqrt (C.complex (~4.0, 1E~9)), (0.0, 2.0))
      val () = closeMod 1E~7 "sqrt just below the cut"
                 (C.sqrt (C.complex (~4.0, ~1E~9)), (0.0, ~2.0))
    in () end

  (* ---- constants, conversions, predicates, folds ---- *)
  fun constantTests () =
    let
      val () = Harness.section "Constants, conversions and predicates"
      val z = C.complex (3.0, ~4.0)
      val () = Harness.check "zero" (sameC (C.zero, C.complex (0.0, 0.0)))
      val () = Harness.check "one" (sameC (C.one, C.complex (1.0, 0.0)))
      val () = Harness.check "i" (sameC (C.i, C.complex (0.0, 1.0)))
      val () = Harness.check "i * i = ~1"
                 (C.equal (C.mul (C.i, C.i), C.complex (~1.0, 0.0)))
      val () = Harness.check "fromReal" (sameC (C.fromReal 2.5, C.complex (2.5, 0.0)))
      val () = Harness.check "toPair"
                 (let val (a, b) = C.toPair z
                  in Real.== (a, 3.0) andalso Real.== (b, ~4.0) end)
      val () = Harness.check "complex o toPair = id"
                 (sameC (C.complex (C.toPair z), z))
      val () = Harness.check "neg" (sameC (C.neg z, C.complex (~3.0, 4.0)))
      val () = Harness.check "z + neg z = 0" (C.equal (C.add (z, C.neg z), C.zero))
      val () = closeMod 1E~14 "inv (3 - 4i) = 0.12 + 0.16i" (C.inv z, (0.12, 0.16))
      val () = Harness.check "inv i = ~i" (C.equal (C.inv C.i, C.complex (0.0, ~1.0)))
      val () = closeMod 1E~14 "z * inv z = 1" (C.mul (z, C.inv z), (1.0, 0.0))
      val () = closeMod 1E~14 "inv of a huge number stays finite"
                 (C.inv (C.complex (1E200, 1E200)), (5E~201, ~5E~201))
      val () = Harness.check "inv zero is NaN" (C.isNaN (C.inv C.zero))
      val () = Harness.check "norm (3 - 4i) = 25" (Real.== (C.norm z, 25.0))
      val () = Harness.check "norm = abs^2"
                 (approx 1E~12 (C.norm (C.complex (1.5, 2.5)),
                                C.abs (C.complex (1.5, 2.5)) * C.abs (C.complex (1.5, 2.5))))
      val () = Harness.check "cis 0 = 1" (C.equal (C.cis 0.0, C.one))
      val () = closeMod 1E~14 "cis (pi/2) = i" (C.cis (pi / 2.0), (0.0, 1.0))
      val () = closeMod 1E~14 "cis (pi/3)" (C.cis (pi / 3.0), (0.5, Math.sqrt 3.0 / 2.0))
      val () = Harness.check "cis theta = exp (i theta)"
                 (nearC 1E~14 (C.cis 1.25, C.exp (C.complex (0.0, 1.25))))
      val () = Harness.check "|cis theta| = 1" (approx 1E~14 (C.abs (C.cis 2.0), 1.0))

      val () = Harness.check "isNaN: real part" (C.isNaN (C.complex (nan, 1.0)))
      val () = Harness.check "isNaN: imaginary part" (C.isNaN (C.complex (1.0, nan)))
      val () = Harness.check "isNaN: ordinary" (not (C.isNaN z))
      val () = Harness.check "isNaN: infinity is not NaN"
                 (not (C.isNaN (C.complex (inf, ~inf))))
      val () = Harness.check "isFinite: ordinary" (C.isFinite z)
      val () = Harness.check "isFinite: infinity" (not (C.isFinite (C.complex (1.0, inf))))
      val () = Harness.check "isFinite: NaN" (not (C.isFinite (C.complex (nan, 1.0))))

      val () = Harness.check "equal: same" (C.equal (z, C.complex (3.0, ~4.0)))
      val () = Harness.check "equal: differs in im" (not (C.equal (z, C.complex (3.0, 4.0))))
      val () = Harness.check "equal: differs in re" (not (C.equal (z, C.complex (3.5, ~4.0))))
      val () = Harness.check "equal: 0.0 and ~0.0"
                 (C.equal (C.complex (0.0, ~0.0), C.complex (~0.0, 0.0)))
      val () = Harness.check "equal: NaN equals nothing"
                 (not (C.equal (C.complex (nan, 0.0), C.complex (nan, 0.0))))
      val () = Harness.check "approxEq: within tolerance"
                 (C.approxEq 1E~6 (z, C.complex (3.0000003, ~4.0000004)))
      val () = Harness.check "approxEq: outside tolerance"
                 (not (C.approxEq 1E~6 (z, C.complex (3.000001, ~4.000001))))
      val () = Harness.check "approxEq: measures the modulus of the difference"
                 (C.approxEq 5.0 (C.zero, z)
                  andalso not (C.approxEq 4.999 (C.zero, z)))
      val () = Harness.check "approxEq: equal infinities"
                 (C.approxEq 0.0 (C.complex (inf, 1.0), C.complex (inf, 1.0)))
      val () = Harness.check "approxEq: NaN is close to nothing"
                 (not (C.approxEq 1E300 (C.complex (nan, 0.0), C.complex (nan, 0.0))))
      val () = Harness.check "approxEq: zero tolerance means equal"
                 (C.approxEq 0.0 (z, z))

      val () = Harness.check "compare: real part decides"
                 (C.compare (C.complex (1.0, 9.0), C.complex (2.0, 0.0)) = LESS)
      val () = Harness.check "compare: then the imaginary part"
                 (C.compare (C.complex (1.0, 9.0), C.complex (1.0, 0.0)) = GREATER)
      val () = Harness.check "compare: equal" (C.compare (z, z) = EQUAL)
      val () = Harness.check "compare: 0.0 and ~0.0 are equal"
                 (C.compare (C.complex (0.0, ~0.0), C.zero) = EQUAL)
      val () = Harness.check "compare: antisymmetric"
                 (C.compare (C.i, C.one) = LESS andalso C.compare (C.one, C.i) = GREATER)
      val () = Harness.check "compare: NaN raises Unordered"
                 ((ignore (C.compare (C.complex (nan, 0.0), C.zero)); false)
                  handle IEEEReal.Unordered => true | _ => false)

      val () = Harness.check "sum [] = zero" (sameC (C.sum [], C.zero))
      val () = Harness.check "product [] = one" (sameC (C.product [], C.one))
      val () = Harness.check "sum"
                 (C.equal (C.sum [C.complex (1.0, 2.0), C.complex (3.0, ~5.0), C.i],
                           C.complex (4.0, ~2.0)))
      val () = Harness.check "product"
                 (C.equal (C.product [C.complex (1.0, 2.0), C.complex (3.0, ~1.0), C.i],
                           C.complex (~5.0, 5.0)))
      val () = Harness.check "sum of the 7th roots of unity = 0"
                 (C.approxEq 1E~13 (C.sum (C.nthRoots (C.one, 7)), C.zero))
      val () = closeMod 1E~13 "product of the 7th roots of unity = 1"
                 (C.product (C.nthRoots (C.one, 7)), (1.0, 0.0))
      val () = Harness.check "sum of one element keeps it"
                 (sameC (C.sum [z], z))
    in () end

  (* ---- powInt, powReal, logarithms, nthRoot ---- *)
  fun powerTests () =
    let
      val () = Harness.section "powInt, powReal, logarithms, nthRoot"
      val two = C.fromReal 2.0
      val z = C.complex (3.0, 4.0)
      (* Read through a ref so that no compiler folds the constant. *)
      val minInt = ref (case Int.minInt of SOME m => m | NONE => ~1073741824)

      val () = exactly "powInt (2, 10) = 1024 exactly" (C.powInt (two, 10), (1024.0, 0.0))
      val () = exactly "powInt (2, 3) = 8 exactly" (C.powInt (two, 3), (8.0, 0.0))
      val () = exactly "powInt (2, ~3) = 0.125 exactly" (C.powInt (two, ~3), (0.125, 0.0))
      val () = exactly "powInt (3 + 4i, 2) = ~7 + 24i" (C.powInt (z, 2), (~7.0, 24.0))
      val () = exactly "powInt (3 + 4i, 3) = ~117 + 44i" (C.powInt (z, 3), (~117.0, 44.0))
      val () = exactly "powInt (1 + i, 8) = 16" (C.powInt (C.complex (1.0, 1.0), 8), (16.0, 0.0))
      val () = Harness.check "powInt (z, 1) = z" (sameC (C.powInt (z, 1), z))
      val () = Harness.check "powInt (z, 0) = 1" (sameC (C.powInt (z, 0), C.one))
      val () = Harness.check "powInt (0, 0) = 1" (sameC (C.powInt (C.zero, 0), C.one))
      val () = Harness.check "powInt (0, 5) = 0" (C.equal (C.powInt (C.zero, 5), C.zero))
      val () = Harness.check "powInt (0, ~1) is NaN" (C.isNaN (C.powInt (C.zero, ~1)))
      val () = Harness.check "powInt (z, ~1) = inv z"
                 (C.equal (C.powInt (z, ~1), C.inv z))
      val () = closeMod 1E~14 "powInt (3 + 4i, ~2)"
                 (C.powInt (z, ~2), (~7.0 / 625.0, ~24.0 / 625.0))
      val () = Harness.check "powers of i cycle exactly"
                 (List.all
                    (fn (n, w) => C.equal (C.powInt (C.i, n), C.complex w))
                    [(0, (1.0, 0.0)), (1, (0.0, 1.0)), (2, (~1.0, 0.0)),
                     (3, (0.0, ~1.0)), (4, (1.0, 0.0)), (5, (0.0, 1.0)),
                     (~1, (0.0, ~1.0)), (~2, (~1.0, 0.0)), (~3, (0.0, 1.0)),
                     (1001, (0.0, 1.0)), (~1002, (~1.0, 0.0))])
      val () = Harness.check "powInt of an infinite real, exponent 1"
                 (sameC (C.powInt (C.complex (inf, 0.0), 1), C.complex (inf, 0.0)))
      val () = Harness.check "powInt (~1, most negative int) = 1"
                 (C.equal (C.powInt (C.fromReal ~1.0, !minInt), C.one))
      val () = Harness.check "powInt (0.5, large) underflows to 0"
                 (C.equal (C.powInt (C.fromReal 0.5, 5000), C.zero))
      val () = closeMod 1E~12 "pow (2, 3) is 8 only up to rounding"
                 (C.pow (two, C.fromReal 3.0), (8.0, 0.0))
      val () = Harness.check "powInt agrees with pow, n = ~6 .. 6"
                 (List.all
                    (fn n => n = 0 orelse
                       nearC 1E~12 (C.powInt (C.complex (1.25, ~0.75), n),
                                    C.pow (C.complex (1.25, ~0.75),
                                           C.fromReal (real n))))
                    [~6, ~5, ~4, ~3, ~2, ~1, 1, 2, 3, 4, 5, 6])

      val () = Harness.check "powReal (z, 0) = 1" (sameC (C.powReal (z, 0.0), C.one))
      val () = Harness.check "powReal (0, 0) = 1" (sameC (C.powReal (C.zero, 0.0), C.one))
      val () = Harness.check "powReal (0, 2.5) = 0"
                 (C.equal (C.powReal (C.zero, 2.5), C.zero))
      val () = Harness.check "powReal (0, ~1) is NaN" (C.isNaN (C.powReal (C.zero, ~1.0)))
      val () = closeMod 1E~14 "powReal (2, 3) = 8" (C.powReal (two, 3.0), (8.0, 0.0))
      val () = Harness.check "powReal of a positive real is exactly real"
                 (same1 (C.im (C.powReal (C.fromReal 7.3, 2.6)), 0.0))
      val () = Harness.check "powReal of a positive real, overflowing modulus"
                 (sameC (C.powReal (C.fromReal 1E200, 2.0), C.complex (inf, 0.0)))
      val () = closeMod 1E~13 "powReal (~8, 1/3) = 1 + sqrt 3 i"
                 (C.powReal (C.fromReal ~8.0, 1.0 / 3.0), (1.0, Math.sqrt 3.0))
      val () = closeMod 1E~13 "powReal (i, 0.5) = (1 + i) / sqrt 2"
                 (C.powReal (C.i, 0.5), (Math.sqrt 0.5, Math.sqrt 0.5))
      val () = Harness.check "powReal agrees with pow"
                 (List.all
                    (fn x => nearC 1E~13 (C.powReal (z, x), C.pow (z, C.fromReal x)))
                    [~2.5, ~1.0, ~0.25, 0.5, 1.0, 1.75, 3.0])

      val () = closeMod 1E~14 "log10 1000 = 3" (C.log10 (C.fromReal 1000.0), (3.0, 0.0))
      val () = closeMod 1E~14 "log10 (~100) = 2 + (pi / ln 10) i"
                 (C.log10 (C.fromReal ~100.0), (2.0, pi / Math.ln 10.0))
      val () = closeMod 1E~14 "log10 i" (C.log10 C.i, (0.0, 0.6821881769209206))
      val () = exactly "log2 8 = 3 exactly" (C.log2 (C.fromReal 8.0), (3.0, 0.0))
      val () = exactly "log2 (2^~30) = ~30 exactly"
                 (C.log2 (C.fromReal (1.0 / 1073741824.0)), (~30.0, 0.0))
      val () = exactly "log2 of the smallest real = ~1074 exactly"
                 (C.log2 (C.fromReal Real.minPos), (~1074.0, 0.0))
      val () = closeMod 1E~14 "log2 (1 + i) = 0.5 + (pi / (4 ln 2)) i"
                 (C.log2 (C.complex (1.0, 1.0)), (0.5, pi / (4.0 * Math.ln 2.0)))
      val () = Harness.check "log2 0 = ~inf"
                 (Real.== (C.re (C.log2 C.zero), ~inf))
      val () = closeMod 1E~14 "logBase (2, 8) = 3"
                 (C.logBase (two, C.fromReal 8.0), (3.0, 0.0))
      val () = closeMod 1E~14 "logBase (i, ~1) = 2"
                 (C.logBase (C.i, C.fromReal ~1.0), (2.0, 0.0))
      val () = Harness.check "logBase (b, z) = ln z / ln b"
                 (nearC 1E~14 (C.logBase (z, C.complex (~2.0, 0.5)),
                               C.divide (C.ln (C.complex (~2.0, 0.5)), C.ln z)))
      val () = Harness.check "pow (b, logBase (b, z)) = z"
                 (nearC 1E~13 (C.pow (z, C.logBase (z, C.complex (~2.0, 0.5))),
                               C.complex (~2.0, 0.5)))

      val () = closeMod 1E~13 "nthRoot (~8, 3) = 1 + sqrt 3 i"
                 (C.nthRoot (C.fromReal ~8.0, 3), (1.0, Math.sqrt 3.0))
      val () = closeMod 1E~13 "nthRoot (16, 4) = 2" (C.nthRoot (C.fromReal 16.0, 4), (2.0, 0.0))
      val () = Harness.check "nthRoot = hd o nthRoots, n = 1 .. 9"
                 (List.all
                    (fn n => C.equal (C.nthRoot (C.complex (~2.0, ~3.0), n),
                                      hd (C.nthRoots (C.complex (~2.0, ~3.0), n))))
                    [1, 2, 3, 4, 5, 6, 7, 8, 9])
      val () = Harness.check "nthRoot (z, n) ^ n = z"
                 (List.all
                    (fn n => nearC 1E~12 (C.powInt (C.nthRoot (z, n), n), z))
                    [1, 2, 3, 5, 8, 13])
      val () = Harness.check "nthRoot (0, 4) = 0" (C.equal (C.nthRoot (C.zero, 4), C.zero))
      val () = Harness.check "nthRoot (z, 0) raises exactly Domain"
                 (raisesDomain (fn () => C.nthRoot (z, 0)))
      val () = Harness.check "nthRoot (z, ~2) raises exactly Domain"
                 (raisesDomain (fn () => C.nthRoot (z, ~2)))
    in () end

  (* ---- expm1, log1p, sec, csc, cot: special values ---- *)
  fun specialTests () =
    let
      val () = Harness.section "expm1, log1p, sec, csc, cot: special values"
      val () = Harness.check "expm1 0 = 0" (sameC (C.expm1 C.zero, C.zero))
      val () = Harness.check "log1p 0 = 0" (sameC (C.log1p C.zero, C.zero))
      val () = exactly "expm1 keeps a tiny real argument"
                 (C.expm1 (C.fromReal 1E~20), (1E~20, 0.0))
      val () = exactly "log1p keeps a tiny real argument"
                 (C.log1p (C.fromReal 1E~20), (1E~20, 0.0))
      val () = Harness.check "exp z - 1 loses the same argument"
                 (C.equal (C.sub (C.exp (C.fromReal 1E~20), C.one), C.zero))
      val () = Harness.check "expm1 of a large real overflows cleanly"
                 (sameC (C.expm1 (C.fromReal 710.0), C.complex (inf, 0.0)))
      val () = closeMod 1E~14 "expm1 of a very negative argument = ~1"
                 (C.expm1 (C.complex (~800.0, 1.0)), (~1.0, 0.0))
      val () = closeMod 1E~14 "expm1 (i pi) = ~2" (C.expm1 (C.complex (0.0, pi)), (~2.0, 0.0))
      val () = Harness.check "log1p (~1) = ~inf"
                 (Real.== (C.re (C.log1p (C.fromReal ~1.0)), ~inf))
      val () = closeMod 1E~14 "log1p (~2) = pi i"
                 (C.log1p (C.fromReal ~2.0), (0.0, pi))
      val () = Harness.check "log1p agrees with ln (1 + z) away from zero"
                 (nearC 1E~14 (C.log1p (C.complex (2.0, ~3.0)), C.ln (C.complex (3.0, ~3.0))))
      val () = Harness.check "log1p (expm1 z) = z for small z"
                 (List.all
                    (fn w => nearC 1E~13 (C.log1p (C.expm1 (C.complex w)), C.complex w))
                    [(1E~3, 2E~3), (~1E~8, 1E~9), (0.25, ~0.125), (1E~30, 1E~30),
                     (~0.2, 0.3)])

      val z = C.complex (0.8, ~0.6)
      val () = Harness.check "sec = 1 / cos" (nearC 1E~13 (C.sec z, C.inv (C.cos z)))
      val () = Harness.check "csc = 1 / sin" (nearC 1E~13 (C.csc z, C.inv (C.sin z)))
      val () = Harness.check "cot = 1 / tan" (nearC 1E~13 (C.cot z, C.inv (C.tan z)))
      val () = closeMod 1E~14 "sec 0 = 1" (C.sec C.zero, (1.0, 0.0))
      val () = closeMod 1E~14 "csc (pi/2) = 1" (C.csc (C.fromReal (pi / 2.0)), (1.0, 0.0))
      val () = closeMod 1E~14 "cot (pi/4) = 1" (C.cot (C.fromReal (pi / 4.0)), (1.0, 0.0))
      val () = Harness.check "csc 0 is NaN" (C.isNaN (C.csc C.zero))
      val () = Harness.check "cot 0 is NaN" (C.isNaN (C.cot C.zero))
      val () = Harness.check "1 + cot^2 = csc^2"
                 (nearC 1E~13 (C.add (C.one, C.mul (C.cot z, C.cot z)),
                               C.mul (C.csc z, C.csc z)))
      val () = Harness.check "1 + tan^2 = sec^2"
                 (nearC 1E~13 (C.add (C.one, C.mul (C.tan z, C.tan z)),
                               C.mul (C.sec z, C.sec z)))
      (* cos and sin overflow here; the reciprocals must not turn into NaN. *)
      val far = C.complex (1.0, 800.0)
      val () = Harness.check "cos overflows at Im = 800"
                 (not (C.isFinite (C.cos far)))
      val () = Harness.check "sec at Im = 800 is 0, not NaN"
                 (C.equal (C.sec far, C.zero))
      val () = Harness.check "csc at Im = 800 is 0, not NaN"
                 (C.equal (C.csc far, C.zero))
      val () = closeMod 1E~14 "cot at Im = 800 is ~i" (C.cot far, (0.0, ~1.0))
      val () = closeMod 1E~14 "cot at Im = ~800 is i"
                 (C.cot (C.complex (1.0, ~800.0)), (0.0, 1.0))
      val () = Harness.check "sec is even, csc and cot are odd"
                 (nearC 1E~14 (C.sec (C.neg z), C.sec z)
                  andalso nearC 1E~14 (C.csc (C.neg z), C.neg (C.csc z))
                  andalso nearC 1E~14 (C.cot (C.neg z), C.neg (C.cot z)))
    in () end

  (* ---- fmt ---- *)
  fun fmtTests () =
    let
      val () = Harness.section "fmt: every format against correctly rounded references"
      val () =
        List.app
          (fn (label, zp, expected) =>
             ListPair.app
               (fn ((specName, spec), want) =>
                  Harness.checkString (specName ^ ": " ^ label)
                    (want, C.fmt spec (C.complex zp)))
               (fmtSpecs, expected))
          fmtCases
      val z = C.complex (1.0, 2.0)
      val () = Harness.check "fmt (FIX (SOME ~1)) raises Size"
                 (raisesSize (fn () => C.fmt (StringCvt.FIX (SOME ~1)) z))
      val () = Harness.check "fmt (SCI (SOME ~1)) raises Size"
                 (raisesSize (fn () => C.fmt (StringCvt.SCI (SOME ~1)) z))
      val () = Harness.check "fmt (GEN (SOME 0)) raises Size"
                 (raisesSize (fn () => C.fmt (StringCvt.GEN (SOME 0)) z))
      val () = Harness.checkString "fmt (FIX NONE) is toString"
                 (C.toString (C.complex (~1234.5678915, 0.0000005)),
                  C.fmt (StringCvt.FIX NONE) (C.complex (~1234.5678915, 0.0000005)))
      val () = Harness.checkString "GEN switches to an exponent at 10^n"
                 ("999999 + 1E6i",
                  C.fmt (StringCvt.GEN (SOME 6)) (C.complex (999999.0, 1000000.0)))
      val () = Harness.checkString "GEN switches to an exponent below 1E-4"
                 ("0.0001 + 9.9E-5i",
                  C.fmt (StringCvt.GEN (SOME 6)) (C.complex (0.0001, 0.000099)))
      val () = Harness.checkString "GEN rounding carries into the exponent"
                 ("1E6 + 10i",
                  C.fmt (StringCvt.GEN (SOME 3)) (C.complex (999999.0, 9.9999)))
      val () = Harness.checkString "SCI rounding carries into the exponent"
                 ("1.00E1 + 1.00E-3i",
                  C.fmt (StringCvt.SCI (SOME 2)) (C.complex (9.999, 0.0009996)))
      val () = Harness.checkString "EXACT prints the shortest digits"
                 ("0.1 + 0.30000000000000004i",
                  C.fmt StringCvt.EXACT (C.complex (0.1, 0.1 + 0.2)))
      val () = Harness.checkString "EXACT keeps negative zero"
                 ("-0.0 - 0.0i", C.fmt StringCvt.EXACT (C.complex (~0.0, ~0.0)))
    in () end

  (* ---- scan and fromString ---- *)
  fun showOpt NONE = "NONE"
    | showOpt (SOME z) = C.fmt StringCvt.EXACT z

  fun parseTests () =
    let
      val () = Harness.section "fromString: accepted and rejected forms"
      val () =
        List.app
          (fn (s, want) =>
             Harness.checkString ("fromString \"" ^ s ^ "\"")
               (want, showOpt (C.fromString s)))
          [("1", "0.1E1 + 0.0i"), ("-2.5", "-0.25E1 + 0.0i"),
           ("~2.5", "-0.25E1 + 0.0i"), ("+2.5", "0.25E1 + 0.0i"),
           ("1e-3", "0.1E-2 + 0.0i"), ("1E~3", "0.1E-2 + 0.0i"),
           ("1e+3", "0.1E4 + 0.0i"), (".5", "0.5 + 0.0i"),
           ("2i", "0.0 + 0.2E1i"), ("-0.5i", "0.0 - 0.5i"),
           ("i", "0.0 + 0.1E1i"), ("-i", "0.0 - 0.1E1i"),
           ("+i", "0.0 + 0.1E1i"), ("~i", "0.0 - 0.1E1i"),
           ("1e5i", "0.0 + 0.1E6i"), (".5i", "0.0 + 0.5i"),
           ("3+4i", "0.3E1 + 0.4E1i"), ("3-4i", "0.3E1 - 0.4E1i"),
           ("3 + 4i", "0.3E1 + 0.4E1i"), ("3 - 4i", "0.3E1 - 0.4E1i"),
           ("3 +4i", "0.3E1 + 0.4E1i"), ("3- 4i", "0.3E1 - 0.4E1i"),
           ("1 + i", "0.1E1 + 0.1E1i"), ("1 - i", "0.1E1 - 0.1E1i"),
           ("-.5-.5i", "-0.5 - 0.5i"),
           ("  1.5e3 + 2E-2i  ", "0.15E4 + 0.2E-1i"),
           ("-7.25  -  0.125i", "-0.725E1 - 0.125i"),
           ("1 + -2i", "0.1E1 - 0.2E1i"), ("1 - -2i", "0.1E1 + 0.2E1i"),
           ("1 - ~2i", "0.1E1 + 0.2E1i"), ("1 + +2i", "0.1E1 + 0.2E1i"),
           ("inf", "inf + 0.0i"), ("-inf", "-inf + 0.0i"),
           ("Infinity", "inf + 0.0i"), ("nan", "nan + 0.0i"),
           ("NaN", "nan + 0.0i"), ("infi", "0.0 + infi"),
           ("1 - infi", "0.1E1 - infi"), ("nan + nani", "nan + nani"),
           ("-inf - infinityi", "-inf - infi"), ("INF + NANi", "inf + nani"),
           ("-0", "-0.0 + 0.0i"), ("-0-0i", "-0.0 - 0.0i"), ("0 - 0i", "0.0 - 0.0i"),
           ("007", "0.7E1 + 0.0i"), ("0.000", "0.0 + 0.0i"),
           ("1e400", "inf + 0.0i"), ("-1e400i", "0.0 - infi"),
           ("1e-400", "0.0 + 0.0i"),
           ("1e999999999999999999999", "inf + 0.0i"),
           ("1e-999999999999999999999", "0.0 + 0.0i"),
           ("0e999999999999999999999", "0.0 + 0.0i"),
           (* rejected *)
           ("", "NONE"), ("   ", "NONE"), ("abc", "NONE"), ("+", "NONE"),
           ("-", "NONE"), (".", "NONE"), ("e5", "NONE"),
           ("1 + 2", "NONE"), ("1 + x", "NONE"), ("1 +", "NONE"), ("1 -", "NONE"),
           ("1+2i junk", "NONE"), ("1+2i3", "NONE"), ("1 2i", "NONE"),
           ("2 i", "NONE"), ("1 + 2 i", "NONE"), ("1 ~ 2i", "NONE"),
           ("1.", "NONE"), ("1.i", "NONE"), ("1e", "NONE"), ("1e+", "NONE"),
           ("1ei", "NONE"), ("2I", "NONE"), ("2j", "NONE"), ("1,5", "NONE"),
           ("--1", "NONE"), ("1 + 2i + 3i", "NONE"), ("2i + 1", "NONE"),
           ("(1 + 2i)", "NONE"), ("in", "NONE"), ("na", "NONE"),
           ("infinit", "NONE"), ("1 + 2ii", "NONE"), ("0x10", "NONE")]

      val () = Harness.section "scan: what is consumed"
      fun scanRest s =
        case C.scan Substring.getc (Substring.full s) of
            NONE => "NONE"
          | SOME (z, rest) =>
              C.fmt (StringCvt.GEN NONE) z ^ " | " ^ Substring.string rest
      val () =
        List.app
          (fn (s, want) => Harness.checkString ("scan \"" ^ s ^ "\"") (want, scanRest s))
          [("1.5 apples", "1.5 + 0i |  apples"),
           ("3+4i+5", "3 + 4i | +5"),
           ("3+4i, 5", "3 + 4i | , 5"),
           ("  -i)", "0 - 1i | )"),
           ("2 i", "2 + 0i |  i"),
           ("2i i", "0 + 2i |  i"),
           ("12abc", "12 + 0i | abc"),
           ("1.e5", "1 + 0i | .e5"),
           ("7e", "7 + 0i | e"),
           ("7e+x", "7 + 0i | e+x"),
           ("1.5.5", "1.5 + 0i | .5"),
           ("infinit", "0 + infi | nit"),
           ("nano", "nan + 0i | o"),
           ("4   ", "4 + 0i |    "),
           ("1 + 2", "NONE"),
           ("1 - x", "NONE"),
           ("x", "NONE"),
           ("", "NONE")]
      val () = Harness.check "leading whitespace of every kind is skipped"
                 (case C.fromString "\t\n 1.5e3 + 2E-2i \n" of
                      SOME z => C.equal (z, C.complex (1500.0, 0.02))
                    | NONE => false)
      val () = Harness.check "scan works with StringCvt.scanString"
                 (case StringCvt.scanString C.scan "  6 - 8i trailing" of
                      SOME z => C.equal (z, C.complex (6.0, ~8.0))
                    | NONE => false)

      val () = Harness.section "fromString: exact decimal to binary conversion"
      val () =
        List.app
          (fn (s, want) =>
             Harness.checkString ("reads " ^ s) (want, showOpt (C.fromString s)))
          decimalCases
      val () = Harness.check "reads the largest real back"
                 (case C.fromString "1.7976931348623157e308" of
                      SOME z => Real.== (C.re z, Real.maxFinite)
                    | NONE => false)
      val () = Harness.check "half way past the largest real is infinity"
                 (case C.fromString "1.7976931348623159e308" of
                      SOME z => Real.== (C.re z, inf)
                    | NONE => false)
      val () = Harness.check "reads the smallest real back"
                 (case C.fromString "5e-324" of
                      SOME z => Real.== (C.re z, Real.minPos)
                    | NONE => false)
      val () = Harness.check "a long run of digits is read exactly"
                 (case C.fromString ("0." ^ CharVector.tabulate (400, fn _ => #"3")) of
                      SOME z => Real.== (C.re z, 1.0 / 3.0)
                    | NONE => false)
      val () = Harness.check "toString output reads back"
                 (case C.fromString (C.toString (C.complex (~1.5, 0.25))) of
                      SOME z => C.equal (z, C.complex (~1.5, 0.25))
                    | NONE => false)
      val () = Harness.check "toString of non-finite values reads back"
                 (case C.fromString (C.toString (C.complex (~inf, inf))) of
                      SOME z => C.equal (z, C.complex (~inf, inf))
                    | NONE => false)
    in () end

  (* ---- divide with distinct operands, roots for n = 1 .. 12 ---- *)
  fun vectorTests () =
    let
      val () = Harness.section "divide: distinct operands"
      val () =
        List.app
          (fn (p, q, w) =>
             closeMod 1E~14 (pt p ^ " / " ^ pt q) (C.divide (C.complex p, C.complex q), w))
          [((1.0, 2.0), (3.0, ~4.0), (~0.2, 0.4)),
           ((~7.0, 24.0), (3.0, 4.0), (3.0, 4.0)),
           ((5.0, 0.0), (0.0, 2.0), (0.0, ~2.5)),
           ((1.0, 0.0), (0.0, 1.0), (0.0, ~1.0)),
           ((2.0, ~3.0), (~1.0, ~1.0), (0.5, 2.5)),
           ((0.0, 1.0), (2.0, 0.0), (0.0, 0.5)),
           ((4.0, 2.0), (1.0, ~1.0), (1.0, 3.0)),
           ((~6.0, ~8.0), (0.0, ~2.0), (4.0, ~3.0))]

      val () = Harness.section "nthRoots: n = 1 .. 12"
      val zs = [C.complex (8.0, 0.0), C.complex (~3.0, 4.0), C.complex (0.0, ~2.0),
                C.complex (1E~6, 1E6)]
      val () =
        List.app
          (fn n =>
             Harness.check ("n = " ^ Int.toString n ^ ": n roots, each w^n = z")
               (List.all
                  (fn z =>
                     let val rs = C.nthRoots (z, n)
                     in
                       length rs = n
                       andalso List.all (fn w => nearC 1E~11 (C.powInt (w, n), z)) rs
                     end)
                  zs))
          [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
      val () =
        Harness.check "roots of a nonzero number are pairwise distinct"
          (let
             val rs = C.nthRoots (C.complex (~3.0, 4.0), 12)
             fun distinct [] = true
               | distinct (w :: ws) =
                   List.all (fn v => not (C.approxEq 1E~6 (v, w))) ws
                   andalso distinct ws
           in distinct rs end)
      val () =
        Harness.check "roots are ordered by increasing argument step 2 pi / n"
          (let
             val rs = C.nthRoots (C.complex (~3.0, 4.0), 7)
             val step = C.cis (2.0 * pi / 7.0)
             fun ok (a :: b :: rest) =
                   nearC 1E~13 (C.mul (a, step), b) andalso ok (b :: rest)
               | ok _ = true
           in ok rs end)
    in () end

  (* ---- properties ---- *)
  fun propertyTests () =
    let
      val () = Harness.section "Properties (sml-check), wide range"
      fun showC z = C.fmt StringCvt.EXACT z
      fun show2 (a, b) = showC a ^ ", " ^ showC b

      val unitGen = Check.realRange (~1.0, 1.0)
      fun boxGen r =
        Check.map (fn (a, b) => C.complex (r * a, r * b))
          (Check.tuple2 (unitGen, unitGen))
      (* Components m * 10^k: magnitudes from 10^lo to 10^hi in one run. *)
      fun wideComponent (lo, hi) =
        Check.map (fn (m, k) => 10.0 * m * Math.pow (10.0, real k))
          (Check.tuple2 (unitGen, Check.intRange (lo, hi)))
      fun wideGen range =
        Check.map C.complex (Check.tuple2 (wideComponent range, wideComponent range))
      fun nonZero g = Check.filter (fn z => C.abs z > 0.0) g

      fun prop1 name g p = Harness.check name (holds (Check.forAll g showC p))
      fun prop2 name g p =
        Harness.check name (holds (Check.forAll (Check.tuple2 (g, g)) show2 p))

      val () = prop2 "prop: divide (mul (a, b), b) = a" (nonZero (wideGen (~20, 20)))
                 (fn (a, b) => nearC 1E~13 (C.divide (C.mul (a, b), b), a))
      val () = prop2 "prop: mul (divide (a, b), b) = a" (nonZero (wideGen (~20, 20)))
                 (fn (a, b) => nearC 1E~13 (C.mul (C.divide (a, b), b), a))
      val () = prop1 "prop: z * inv z = 1" (nonZero (wideGen (~100, 100)))
                 (fn z => nearC 1E~13 (C.mul (z, C.inv z), C.one))
      val () = prop2 "prop: exp (a + b) = exp a * exp b" (boxGen 5.0)
                 (fn (a, b) =>
                    nearC 1E~12 (C.exp (C.add (a, b)), C.mul (C.exp a, C.exp b)))
      val () = prop1 "prop: sqrt z * sqrt z = z" (nonZero (wideGen (~140, 140)))
                 (fn z => let val s = C.sqrt z in nearC 1E~13 (C.mul (s, s), z) end)
      val () = prop1 "prop: sqrt has a non-negative real part" (wideGen (~140, 140))
                 (fn z => C.re (C.sqrt z) >= 0.0)
      val () = prop1 "prop: fromPolar o toPolar = id" (nonZero (wideGen (~100, 100)))
                 (fn z => nearC 1E~13 (C.fromPolar (C.toPolar z), z))
      val () = prop1 "prop: exp (ln z) = z" (nonZero (wideGen (~100, 100)))
                 (fn z => nearC 1E~11 (C.exp (C.ln z), z))
      val () = prop1 "prop: norm z = re (z * conj z)" (boxGen 100.0)
                 (fn z => approx 1E~9 (C.norm z, C.re (C.mul (z, C.conj z))))

      (* f (f^-1 z) = z for the six inverses. *)
      fun inverse name f g =
        prop1 ("prop: " ^ name) (boxGen 3.0)
          (fn z => C.abs (C.sub (f (g z), z)) <= 1E~10 * (1.0 + C.abs z))
      val () = inverse "sin (asin z) = z" C.sin C.asin
      val () = inverse "cos (acos z) = z" C.cos C.acos
      val () = inverse "tan (atan z) = z" C.tan C.atan
      val () = inverse "sinh (asinh z) = z" C.sinh C.asinh
      val () = inverse "cosh (acosh z) = z" C.cosh C.acosh
      val () = inverse "tanh (atanh z) = z" C.tanh C.atanh
      val () = prop1 "prop: acosh has a non-negative real part" (boxGen 3.0)
                 (fn z => C.re (C.acosh z) >= 0.0)
      val () = prop1 "prop: asin z + acos z = pi / 2" (boxGen 3.0)
                 (fn z => C.approxEq 1E~12 (C.add (C.asin z, C.acos z),
                                            C.fromReal (pi / 2.0)))

      val () = prop1 "prop: log1p (expm1 z) = z" (boxGen 0.3)
                 (fn z => nearC 1E~12 (C.log1p (C.expm1 z), z))
      val () = prop1 "prop: expm1 z = exp z - 1 to absolute accuracy" (boxGen 5.0)
                 (fn z => C.abs (C.sub (C.expm1 z, C.sub (C.exp z, C.one)))
                          <= 1E~13 * (1.0 + C.abs (C.exp z)))
      val () = prop1 "prop: log2 z * ln 2 = ln z" (nonZero (wideGen (~100, 100)))
                 (fn z => nearC 1E~13 (C.scale (Math.ln 2.0, C.log2 z), C.ln z))
      val () = prop1 "prop: log10 z * ln 10 = ln z" (nonZero (wideGen (~100, 100)))
                 (fn z => nearC 1E~13 (C.scale (Math.ln 10.0, C.log10 z), C.ln z))

      val powGen =
        Check.tuple3 (Check.filter (fn z => C.abs z > 0.1) (boxGen 2.0),
                      Check.intRange (~9, 9), Check.intRange (~9, 9))
      fun show3 (z, m, n) = showC z ^ ", " ^ Int.toString m ^ ", " ^ Int.toString n
      val () =
        Harness.check "prop: powInt (z, m + n) = powInt (z, m) * powInt (z, n)"
          (holds (Check.forAll powGen show3
                    (fn (z, m, n) =>
                       nearC 1E~11 (C.powInt (z, m + n),
                                    C.mul (C.powInt (z, m), C.powInt (z, n))))))
      val () =
        Harness.check "prop: powInt (z, n) = pow (z, n)"
          (holds (Check.forAll powGen show3
                    (fn (z, _, n) =>
                       nearC 1E~11 (C.powInt (z, n), C.pow (z, C.fromReal (real n))))))
      val () =
        Harness.check "prop: powInt (z, ~n) = inv (powInt (z, n))"
          (holds (Check.forAll powGen show3
                    (fn (z, _, n) =>
                       nearC 1E~12 (C.powInt (z, ~n), C.inv (C.powInt (z, n))))))

      val () = prop2 "prop: compare is antisymmetric" (boxGen 2.0)
                 (fn (a, b) =>
                    case (C.compare (a, b), C.compare (b, a)) of
                        (LESS, GREATER) => true
                      | (GREATER, LESS) => true
                      | (EQUAL, EQUAL) => C.equal (a, b)
                      | _ => false)
      val () =
        Harness.check "prop: sum and product agree with folds"
          (holds (Check.forAll (Check.listOf (boxGen 2.0))
                    (fn zs => String.concatWith "; " (List.map showC zs))
                    (fn zs =>
                       sameC (C.sum zs, List.foldl (fn (z, acc) => C.add (acc, z)) C.zero zs)
                       andalso
                       sameC (C.product zs,
                              List.foldl (fn (z, acc) => C.mul (acc, z)) C.one zs))))

      val () = Harness.section "Properties (sml-check): text round trips"
      (* toString keeps 6 decimals: reading it back gives z to within half a
         unit of the sixth decimal (or the nearest real, for large z), and
         printing again gives the same text. *)
      fun within6 (x, y) =
        Real.abs (x - y) <= 5.000001E~7 + 1E~14 * Real.abs x
      val () = prop1 "prop: fromString (toString z) is z to 6 decimals"
                 (wideGen (~9, 14))
                 (fn z =>
                    case C.fromString (C.toString z) of
                        SOME w => within6 (C.re z, C.re w)
                                  andalso within6 (C.im z, C.im w)
                                  andalso C.toString w = C.toString z
                      | NONE => false)
      val () = prop1 "prop: fromString (fmt EXACT z) = z bit for bit"
                 (wideGen (~320, 306))
                 (fn z =>
                    case C.fromString (C.fmt StringCvt.EXACT z) of
                        SOME w => sameC (w, z)
                      | NONE => false)
      val () = prop1 "prop: fromString (fmt (SCI (SOME 16)) z) = z bit for bit"
                 (wideGen (~300, 300))
                 (fn z =>
                    case C.fromString (C.fmt (StringCvt.SCI (SOME 16)) z) of
                        SOME w => sameC (w, z)
                      | NONE => false)
      val () = prop1 "prop: fromString (fmt (GEN (SOME 17)) z) = z bit for bit"
                 (wideGen (~300, 300))
                 (fn z =>
                    case C.fromString (C.fmt (StringCvt.GEN (SOME 17)) z) of
                        SOME w => sameC (w, z)
                      | NONE => false)
      val () = prop1 "prop: fmt (FIX NONE) = toString" (wideGen (~12, 25))
                 (fn z => C.fmt (StringCvt.FIX NONE) z = C.toString z)
      val () = prop1 "prop: scan stops where the number ends" (wideGen (~30, 30))
                 (fn z =>
                    let val s = C.fmt StringCvt.EXACT z
                    in
                      case C.scan Substring.getc (Substring.full (s ^ " + tail")) of
                          SOME (w, rest) =>
                            sameC (w, z) andalso Substring.string rest = " + tail"
                        | NONE => false
                    end)
    in () end

  (* ---- regression tests for the review findings ----

     Inputs whose last bit matters are built from exact operations (powers of
     two, small integers) or read with `fromString`, never written as decimal
     literals: a compiler's own literal reader may be an ulp off. *)
  fun pow2r k =
    let fun go (acc, j) = if j = 0 then acc else go (acc * 2.0, j - 1)
    in if k >= 0 then go (1.0, k) else 1.0 / go (1.0, ~k) end
  (* 2^k for any k down to the smallest subnormal, by exact halving. *)
  fun tiny2 k =
    let fun go (acc, j) = if j = 0 then acc else go (acc * 0.5, j - 1)
    in go (1.0, ~k) end
  fun relClose tol (x, y) = Real.abs (x - y) <= tol * Real.abs y
  fun rd s = valOf (C.fromString s)
  fun repeat (c, n) = CharVector.tabulate (n, fn _ => c)

  fun reviewPowIntTests () =
    let
      val () = Harness.section "powInt: negative exponents at the edge of the range"
      val two = C.fromReal 2.0
      val z = C.complex (3.0, 4.0)
      val minInt = ref (case Int.minInt of SOME m => m | NONE => ~1073741824)
      val () = Harness.check "powInt (2, ~1050) = 2^-1050 exactly"
                 (sameC (C.powInt (two, ~1050), C.complex (tiny2 ~1050, 0.0)))
      val () = Harness.check "powInt (2, ~1074) is the smallest real"
                 (sameC (C.powInt (two, ~1074), C.complex (Real.minPos, 0.0)))
      val () = Harness.check "powInt (0.5, 1050) = 2^-1050 exactly"
                 (sameC (C.powInt (C.fromReal 0.5, 1050), C.complex (tiny2 ~1050, 0.0)))
      val () = Harness.check "powInt (2, ~2000) = 0"
                 (C.equal (C.powInt (two, ~2000), C.zero))
      val () = Harness.check "powInt (3 + 4i, ~500) = 0"
                 (C.equal (C.powInt (z, ~500), C.zero))
      val () = Harness.check "powInt (1E200, ~2) = 0"
                 (C.equal (C.powInt (C.fromReal 1E200, ~2), C.zero))
      val () = Harness.check "powInt (0.5, ~2000) = inf + 0i"
                 (sameC (C.powInt (C.fromReal 0.5, ~2000), C.complex (inf, 0.0)))
      val () = Harness.check "powInt (inf, ~1) = 0"
                 (C.equal (C.powInt (C.complex (inf, 0.0), ~1), C.zero))
      val () = Harness.check "powInt (~inf + inf i, ~3) = 0"
                 (C.equal (C.powInt (C.complex (~inf, inf), ~3), C.zero))
      val () = Harness.check "powInt (2, most negative int) = 0"
                 (C.equal (C.powInt (two, !minInt), C.zero))
      val () = Harness.check "powInt (0.5, most negative int) = inf + 0i"
                 (sameC (C.powInt (C.fromReal 0.5, !minInt), C.complex (inf, 0.0)))
      val () = Harness.check "powInt (0, ~3) is still NaN"
                 (C.isNaN (C.powInt (C.zero, ~3)))
      val () = Harness.check "powInt (NaN, ~3) is NaN"
                 (C.isNaN (C.powInt (C.complex (nan, 1.0), ~3)))
      (* 5^-440 is about 2.8E-308 although 5^440 overflows. *)
      val () = closeMod 1E~11 "powInt (3 + 4i, ~440) is finite and right"
                 (C.powInt (z, ~440), (2.618230556602155E~308, 1.098181936632644E~308))
      val () = Harness.check "powInt (z, ~440) * powInt (z, 220)^2 = 1"
                 (nearC 1E~11
                    (C.mul (C.mul (C.powInt (z, ~440), C.powInt (z, 220)),
                            C.powInt (z, 220)), C.one))
      val () = Harness.check "no negative power of a finite nonzero number is NaN"
                 (List.all
                    (fn (w, n) => not (C.isNaN (C.powInt (C.complex w, n))))
                    [((3.0, 4.0), ~1000), ((~1.5, 2.5), ~1000), ((0.3, ~0.4), ~1000),
                     ((1E~200, 1E~200), ~2), ((1E200, ~1E200), ~2),
                     ((1E~5, 3E~5), ~100), ((~7.0, 0.0), ~999), ((0.0, 7.0), ~999),
                     ((0.0, ~1E~3), ~1001), ((1E~320, 0.0), ~1),
                     ((1E~320, 1E~320), ~1), ((1E300, 1E300), ~1)])
      val () = Harness.check "a tiny base to a negative power overflows, in modulus"
                 (List.all
                    (fn w => not (C.isFinite (C.powInt (C.complex w, ~100))))
                    [(1E~5, 3E~5), (~1E~5, 0.0), (0.0, 1E~5)])

      val () = Harness.check "powInt (2, 2000) = inf + 0i, no NaN"
                 (sameC (C.powInt (two, 2000), C.complex (inf, 0.0)))
      val () = Harness.check "powInt (~2, 2001) = ~inf, imaginary part zero"
                 (let val (a, b) = C.toPair (C.powInt (C.fromReal ~2.0, 2001))
                  in Real.== (a, ~inf) andalso Real.== (b, 0.0) end)
      val () = Harness.check "powInt (inf, 2) = inf + 0i"
                 (sameC (C.powInt (C.complex (inf, 0.0), 2), C.complex (inf, 0.0)))
      val () = Harness.check "powInt (~inf, 3) = ~inf, imaginary part zero"
                 (let val (a, b) = C.toPair (C.powInt (C.complex (~inf, 0.0), 3))
                  in Real.== (a, ~inf) andalso Real.== (b, 0.0) end)
      val () = Harness.check "powInt (2i, 2000) = inf, imaginary part zero"
                 (let val (a, b) = C.toPair (C.powInt (C.complex (0.0, 2.0), 2000))
                  in Real.== (a, inf) andalso Real.== (b, 0.0) end)
      val () = Harness.check "an overflowing complex power is infinite, not NaN"
                 (List.all
                    (fn (w, n) =>
                       let val p = C.powInt (C.complex w, n)
                       in not (C.isNaN p) andalso not (C.isFinite p) end)
                    [((3.0, 4.0), 500), ((~1.5, 2.5), 1000), ((1E200, 1E200), 2),
                     ((1E155, ~1E155), 3)])
      val () = Harness.check "powers that fit are unchanged: (1 - i)^~20 = ~1/1024"
                 (C.equal (C.powInt (C.complex (1.0, ~1.0), ~20),
                           C.complex (~1.0 / 1024.0, 0.0)))
    in () end

  fun reviewLogTests () =
    let
      val () = Harness.section "log2, log10, logBase, log1p, powReal: near 1 and at overflow"
      val ln2 = Math.ln 2.0
      (* S1: 1 < |z| < 2 used to be 1 + log2 (mantissa), which cancels. *)
      val () = Harness.check "log2 (1 + 2^-52)"
                 (relClose 1E~12 (C.re (C.log2 (C.fromReal (1.0 + pow2r ~52))),
                                  3.203426503814917E~16))
      val () = Harness.check "log2 (1 + 2^-23)"
                 (relClose 1E~12 (C.re (C.log2 (C.fromReal (1.0 + pow2r ~23))),
                                  1.7198264061184464E~7))
      val () = Harness.check "log2 (1 + 2^-10)"
                 (relClose 1E~12 (C.re (C.log2 (C.fromReal (1.0 + pow2r ~10))),
                                  0.0014081943928083889))
      val () = Harness.check "log2 (1 - 2^-30)"
                 (relClose 1E~12 (C.re (C.log2 (C.fromReal (1.0 - pow2r ~30))),
                                  ~1.3436144604913617E~9))
      val () = Harness.check "log2 x * ln 2 = ln x to 1E-12 for x in (1, 2)"
                 (List.all
                    (fn k =>
                       let val x = 1.0 + pow2r (~k)
                       in relClose 1E~12 (C.re (C.log2 (C.fromReal x)) * ln2,
                                          C.re (C.log1p (C.fromReal (pow2r (~k)))))
                       end)
                    [1, 2, 3, 5, 8, 13, 21, 34, 40, 47, 52])
      val () = Harness.check "log2 of every power of two is still exact"
                 (List.all
                    (fn k => sameC (C.log2 (C.fromReal (if k < 0 then tiny2 k else pow2r k)),
                                    C.complex (real k, 0.0)))
                    [~1074, ~1073, ~1023, ~1022, ~700, ~53, ~1, 0, 1, 2, 52, 53, 700, 1023])
      val () = Harness.check "log2 (~4) = 2 + (pi / ln 2) i, real part exact"
                 (Real.== (C.re (C.log2 (C.fromReal ~4.0)), 2.0))
      val () = Harness.check "log10 (1 + 2^-52)"
                 (relClose 1E~12 (C.re (C.log10 (C.fromReal (1.0 + pow2r ~52))),
                                  9.64327466553287E~17))
      val () = Harness.check "log10 (1 + 2^-23)"
                 (relClose 1E~12 (C.re (C.log10 (C.fromReal (1.0 + pow2r ~23))),
                                  5.1771933557663626E~8))

      (* Near the unit circle off the axes |z| rounds to 1. With
         z = -1 + 2^-27 i, |z|^2 - 1 = 2^-54 exactly. *)
      val w = C.complex (~1.0, pow2r ~27)
      val () = Harness.check "ln rounds |z| to 1 here"
                 (Real.== (C.re (C.ln w), 0.0))
      val () = Harness.check "log2 (-1 + 2^-27 i): real part 2^-55 / ln 2"
                 (relClose 1E~12 (C.re (C.log2 w), 4.004283129768647E~17))
      val () = Harness.check "log10 (-1 + 2^-27 i): real part"
                 (relClose 1E~12 (C.re (C.log10 w), 1.2054093331916089E~17))
      val () = Harness.check "logBase (2, -1 + 2^-27 i): real part"
                 (relClose 1E~12 (C.re (C.logBase (C.fromReal 2.0, w)),
                                  4.004283129768647E~17))
      val () = Harness.check "log1p (-2 + 2^-27 i): real part 2^-55"
                 (relClose 1E~12 (C.re (C.log1p (C.complex (~2.0, pow2r ~27))),
                                  pow2r ~55))
      (* 3/5 and 4/5 rounded to reals: |z|^2 - 1 is 4.44E-17, not 0. *)
      val () = Harness.check "log2 (3/5 + 4/5 i): real part"
                 (relClose 1E~12 (C.re (C.log2 (C.complex (3.0 / 5.0, 4.0 / 5.0))),
                                  3.203426503814918E~17))

      (* log1p near the circle |1 + z| = 1: with b = 2^-33 and a = -2^-67,
         2a + b^2 = 0 exactly and |1 + z|^2 - 1 = a^2 = 2^-134. *)
      val () = Harness.check "log1p (-2^-67 + 2^-33 i): real part 2^-135"
                 (relClose 1E~12 (C.re (C.log1p (C.complex (~ (pow2r ~67), pow2r ~33))),
                                  pow2r ~135))
      val () = Harness.check "log1p (-2^-67 + 2^-33 i): imaginary part 2^-33"
                 (relClose 1E~12 (C.im (C.log1p (C.complex (~ (pow2r ~67), pow2r ~33))),
                                  pow2r ~33))
      (* b = 3 * 2^-35, a = -9 * 2^-71 + 2^-90: 2a + b^2 = 2^-89. *)
      val () = Harness.check "log1p near the circle, one bit off it: real part 2^-90"
                 (relClose 1E~12
                    (C.re (C.log1p (C.complex (pow2r ~90 - 9.0 * pow2r ~71, 3.0 * pow2r ~35))),
                     pow2r ~90))
      val () = Harness.check "log1p on the circle at a large angle: -1 + i"
                 (let val (a, b) = C.toPair (C.log1p (C.complex (~1.0, 1.0)))
                  in Real.== (a, 0.0) andalso relClose 1E~14 (b, pi / 2.0) end)
      val () = Harness.check "log1p (conj z) = conj (log1p z) near the circle"
                 (let
                    val p = C.log1p (C.complex (~ (pow2r ~67), ~ (pow2r ~33)))
                    val q = C.log1p (C.complex (~ (pow2r ~67), pow2r ~33))
                  in
                    Real.== (C.re p, C.re q) andalso relClose 1E~13 (C.im p, ~ (C.im q))
                  end)
      val () = Harness.check "log1p of a NaN is NaN"
                 (C.isNaN (C.log1p (C.complex (nan, 0.72)))
                  andalso C.isNaN (C.log1p (C.complex (0.1, nan))))
      val () = Harness.check "log2, log10 of a NaN are NaN"
                 (C.isNaN (C.log2 (C.complex (nan, 0.72)))
                  andalso C.isNaN (C.log10 (C.complex (0.72, nan))))

      (* |z| overflows although z is finite: the real part used to be inf. *)
      val big = C.complex (Real.maxFinite, Real.maxFinite)
      val () = Harness.check "log2 (max + max i) = 1024.5 + ..."
                 (relClose 1E~13 (C.re (C.log2 big), 1024.5))
      val () = Harness.check "log10 (max + max i)"
                 (relClose 1E~13 (C.re (C.log10 big), 308.4052305577487))
      val () = Harness.check "log1p (max + max i)"
                 (relClose 1E~13 (C.re (C.log1p big), 710.1292864836639))
      val () = Harness.check "logBase (2, max + max i)"
                 (relClose 1E~13 (C.re (C.logBase (C.fromReal 2.0, big)), 1024.5))
      val () = Harness.check "logBase (max + max i, max + max i) = 1"
                 (nearC 1E~13 (C.logBase (big, big), C.one))
      val () = Harness.check "powReal (max + max i, 0.5) = sqrt"
                 (nearC 1E~13 (C.powReal (big, 0.5), C.sqrt big))
      val () = Harness.check "log10 of an infinite number is still infinite"
                 (Real.== (C.re (C.log10 (C.complex (inf, 1.0))), inf))
    in () end

  fun reviewTextTests () =
    let
      val () = Harness.section "fmt EXACT: shortest digits at powers of two"
      fun exact x = C.fmt StringCvt.EXACT (C.complex (x, 0.0))
      (* CPython repr of the same doubles, in this library's layout. *)
      val () =
        List.app
          (fn (k, s) =>
             Harness.checkString ("fmt EXACT 2^" ^ Int.toString k)
               (s ^ " + 0.0i", exact (if k < 0 then tiny2 k else pow2r k)))
          [(~24, "0.5960464477539063E-7"), (~44, "0.5684341886080802E-13"),
           (~77, "0.6617444900424222E-23"), (89, "0.6189700196426902E27"),
           (~1017, "0.7120236347223045E-306"), (643, "0.3649952494097756E194"),
           (~1074, "0.5E-323"), (~1022, "0.22250738585072014E-307"),
           (1023, "0.898846567431158E308"), (0, "0.1E1"), (~1, "0.5"), (10, "0.1024E4")]
      val () = Harness.check "fmt EXACT of -2^-24 in the imaginary part"
                 (C.fmt StringCvt.EXACT (C.complex (1.0, ~ (pow2r ~24)))
                  = "0.1E1 - 0.5960464477539063E-7i")
      fun digitsOf s =
        List.length (List.filter Char.isDigit
                       (String.explode (hd (String.tokens (fn c => c = #"E") s))))
      val ks = List.tabulate (2098, fn j => j - 1074)
      val () = Harness.check "every power of two reads back from EXACT bit for bit"
                 (List.all
                    (fn k =>
                       let val x = if k < 0 then tiny2 k else pow2r k
                       in sameC (rd (exact x), C.complex (x, 0.0)) end)
                    ks)
      (* "0." and the digits: at most 17 of them, plus the leading 0. *)
      val () = Harness.check "no power of two needs more than 17 digits"
                 (List.all
                    (fn k => digitsOf (hd (String.tokens (fn c => c = #" ")
                                            (exact (if k < 0 then tiny2 k else pow2r k))))
                             <= 18)
                    ks)
      (* Dropping the last digit, or moving it by one either way, must not
         read back: nothing shorter or equally short and closer exists. *)
      val () = Harness.check "the neighbours of a power of two also read back"
                 (List.all
                    (fn k =>
                       let
                         val x = pow2r k
                         val lo = x - x / 9007199254740992.0
                         val hi = x + x / 4503599627370496.0
                       in
                         sameC (rd (exact lo), C.complex (lo, 0.0))
                         andalso sameC (rd (exact hi), C.complex (hi, 0.0))
                       end)
                    (List.tabulate (400, fn j => 5 * j - 1000)))

      val () = Harness.section "fmt: the digit count is checked whatever the value"
      val odd = [C.complex (nan, inf), C.complex (inf, nan), C.complex (~inf, ~inf),
                 C.complex (nan, 1.0), C.complex (1.0, nan), C.complex (1.0, 2.0)]
      val () = Harness.check "FIX (SOME ~1) raises Size for every value"
                 (List.all (fn z => raisesSize (fn () => C.fmt (StringCvt.FIX (SOME ~1)) z)) odd)
      val () = Harness.check "SCI (SOME ~1) raises Size for every value"
                 (List.all (fn z => raisesSize (fn () => C.fmt (StringCvt.SCI (SOME ~1)) z)) odd)
      val () = Harness.check "GEN (SOME 0) raises Size for every value"
                 (List.all (fn z => raisesSize (fn () => C.fmt (StringCvt.GEN (SOME 0)) z)) odd)
      val () = Harness.checkString "a valid count still prints nan and inf"
                 ("nan - infi", C.fmt (StringCvt.FIX (SOME 0)) (C.complex (nan, ~inf)))
      val () = Harness.checkString "GEN (SOME 1) is the smallest valid count"
                 ("nan + 3i", C.fmt (StringCvt.GEN (SOME 1)) (C.complex (nan, 3.0)))

      val () = Harness.section "fromString: very long inputs"
      val one = C.complex (1.0, 0.0)
      fun reads name (s, z) =
        Harness.check name (case C.fromString s of SOME w => sameC (w, z) | NONE => false)
      (* The exponent used to saturate before the digit count was applied. *)
      val () = reads "0.<1,100,000 zeros>1e1100001 = 1"
                 ("0." ^ repeat (#"0", 1100000) ^ "1e1100001", one)
      val () = reads "1<1,100,000 zeros>e-1100000 = 1"
                 ("1" ^ repeat (#"0", 1100000) ^ "e-1100000", one)
      val () = reads "0.<400 zeros>25e401 = 2.5"
                 ("0." ^ repeat (#"0", 400) ^ "25e401", C.complex (2.5, 0.0))
      val () = reads "an exponent of thirty digits overflows cleanly"
                 ("1e" ^ repeat (#"9", 30), C.complex (inf, 0.0))
      val () = reads "a negative exponent of thirty digits underflows cleanly"
                 ("1e-" ^ repeat (#"9", 30), C.zero)
      val () = reads "zero with a huge exponent is zero"
                 ("0.000e" ^ repeat (#"9", 30), C.zero)
      val () = reads "100,000 sevens overflow"
                 (repeat (#"7", 100000), C.complex (inf, 0.0))
      val () = reads "100,000 sevens after the point = 7/9"
                 ("0." ^ repeat (#"7", 100000), C.complex (7.0 / 9.0, 0.0))
      val () = reads "100,000 sevens, both parts"
                 ("0." ^ repeat (#"7", 100000) ^ " - 0." ^ repeat (#"7", 100000) ^ "e1i",
                  C.complex (7.0 / 9.0, ~70.0 / 9.0))
      (* 2^53 + 1 is a tie between 2^53 and 2^53 + 2; any nonzero digit
         after it, however far out, must round up. Digits past the 800th are
         not accumulated, only noted. *)
      val tie = "9007199254740993"
      val below = C.complex (9007199254740992.0, 0.0)
      val above = C.complex (9007199254740994.0, 0.0)
      val () = reads "tie, exactly: to even" (tie, below)
      val () = reads "tie followed by 2000 zeros: to even"
                 (tie ^ "." ^ repeat (#"0", 2000), below)
      val () = reads "tie, then 2000 zeros and a 1: up"
                 (tie ^ "." ^ repeat (#"0", 2000) ^ "1", above)
      val () = reads "tie, then 700 zeros and a 1: up"
                 (tie ^ "." ^ repeat (#"0", 700) ^ "1", above)
      val () = reads "tie, then 790 zeros and a 1 (around the cut): up"
                 (tie ^ "." ^ repeat (#"0", 790) ^ "1", above)
      val () = reads "tie as an integer with 2000 more digits, exponent back: up"
                 (tie ^ repeat (#"0", 1999) ^ "1e-2000", above)
      val () = reads "tie as an integer with 2000 zeros, exponent back: to even"
                 (tie ^ repeat (#"0", 2000) ^ "e-2000", below)
      val () = reads "just under the tie, 2000 nines: down"
                 ("9007199254740992." ^ repeat (#"9", 2000), below)
      val () = reads "leading zeros do not count as significant digits"
                 (repeat (#"0", 3000) ^ tie ^ "." ^ repeat (#"0", 790) ^ "1", above)
      val () = reads "leading zeros after the point do not either"
                 ("0." ^ repeat (#"0", 3000) ^ tie ^ repeat (#"0", 790) ^ "1e3016", above)
      (* Half the smallest subnormal, 2^-1075, has 752 significant digits
         (computed with CPython's decimal module): exactly that, it rounds to
         even (0); with any excess, up to the smallest subnormal. *)
      val half = "24703282292062327208828439643411068618252990130716" ^
                 "23822127928412503377536351043759326499181808179961" ^
                 "89898282347722858865463328355177969898199387398005" ^
                 "39093906315035659515570226392290858392449105184435" ^
                 "93180284993653615250031937045767824921936562366986" ^
                 "36584807570015857692699037063119282795585513329278" ^
                 "34338409351978015531246597263579574622766465272827" ^
                 "22005637400648549997709659947045402082816622623785" ^
                 "73934507363390079677619305775067401763246736009689" ^
                 "51340535537458516661134223766678604162159680461914" ^
                 "46729184030053005753084904876539171138659164623952" ^
                 "49126236538818796362393732804238910186723484976682" ^
                 "35089863388587925628302755995657524455507255189313" ^
                 "69083625477918694866799496832404970582102851318545" ^
                 "13962138377228261454376934125320985913276672363281" ^
                 "25"
      val () = Harness.check "the 752 digits of 2^-1075 are all here"
                 (size half = 752)
      val () = reads "2^-1075 exactly: to even, 0"
                 ("0." ^ half ^ "e-323", C.zero)
      val () = reads "2^-1075 plus a 1 in the 900th place: the smallest real"
                 ("0." ^ half ^ repeat (#"0", 147) ^ "1e-323", C.complex (Real.minPos, 0.0))
      val () = reads "2^-1075 less a unit in its last place: 0"
                 ("0." ^ String.substring (half, 0, 751) ^ "4" ^ repeat (#"9", 500) ^ "e-323",
                  C.zero)
    in () end

  fun reviewNoteTests () =
    let
      val () = Harness.section "nthRoot, sum, product, inv, cot: signs and edges"
      (* nthRoot keeps the sign of a zero imaginary part; nthRoots does not
         (its first angle is (arg z + 0) / n, and ~0.0 + 0.0 is 0.0). *)
      (* The real part goes through Math.pow and is compared with a
         tolerance; the imaginary part is a zero whose sign is the point. *)
      fun rootIs (z, (x, y)) = relClose 1E~13 (C.re z, x) andalso same1 (C.im z, y)
      val () = Harness.check "nthRoot (4 - 0i, 2) = 2 - 0i, as sqrt"
                 (rootIs (C.nthRoot (C.complex (4.0, ~0.0), 2), (2.0, ~0.0))
                  andalso sameC (C.sqrt (C.complex (4.0, ~0.0)), C.complex (2.0, ~0.0)))
      val () = Harness.check "nthRoot (4 + 0i, 2) = 2 + 0i"
                 (rootIs (C.nthRoot (C.complex (4.0, 0.0), 2), (2.0, 0.0)))
      val () = Harness.check "nthRoot (x - 0i, n) has imaginary part ~0.0 for x >= 0"
                 (List.all
                    (fn (x, n) =>
                       same1 (C.im (C.nthRoot (C.complex (x, ~0.0), n)), ~0.0)
                       andalso same1 (C.im (C.nthRoot (C.complex (x, 0.0), n)), 0.0))
                    [(4.0, 1), (4.0, 2), (8.0, 3), (2.0, 7), (0.0, 3), (1E300, 50)])
      val () = Harness.check "nthRoot (conj z, n) = conj (nthRoot (z, n)) on the negative axis"
                 (List.all
                    (fn (x, n) =>
                       nearC 1E~13 (C.nthRoot (C.complex (x, ~0.0), n),
                                    C.conj (C.nthRoot (C.complex (x, 0.0), n)))
                       andalso C.im (C.nthRoot (C.complex (x, ~0.0), n)) < 0.0)
                    [(~8.0, 3), (~1.0, 2), (~2.0, 7)])
      val () = Harness.check "hd (nthRoots (4 - 0i, 2)) has +0.0 there, and is `equal`"
                 (let val r = hd (C.nthRoots (C.complex (4.0, ~0.0), 2))
                  in rootIs (r, (2.0, 0.0))
                     andalso C.equal (r, C.nthRoot (C.complex (4.0, ~0.0), 2))
                  end)
      val () = Harness.check "nthRoot = hd o nthRoots, also with a zero imaginary part"
                 (List.all
                    (fn (w, n) => C.equal (C.nthRoot (C.complex w, n),
                                           hd (C.nthRoots (C.complex w, n))))
                    [((4.0, ~0.0), 1), ((4.0, ~0.0), 3), ((7.0, 0.0), 50),
                     ((~7.0, ~0.0), 3), ((~7.0, 0.0), 3), ((0.0, ~2.0), 5)])

      val () = Harness.check "product [z] = z: infinite real part"
                 (sameC (C.product [C.complex (inf, 0.0)], C.complex (inf, 0.0)))
      val () = Harness.check "product [z] = z: infinite imaginary part"
                 (sameC (C.product [C.complex (1.0, inf)], C.complex (1.0, inf)))
      val () = Harness.check "product [z] = z: negative zero"
                 (sameC (C.product [C.complex (2.0, ~0.0)], C.complex (2.0, ~0.0)))
      val () = Harness.check "sum [z] = z: negative zeros"
                 (sameC (C.sum [C.complex (~0.0, ~0.0)], C.complex (~0.0, ~0.0)))
      val () = Harness.check "sum [z] = z: infinities"
                 (sameC (C.sum [C.complex (~inf, inf)], C.complex (~inf, inf)))
      val () = Harness.check "product of two elements is mul"
                 (sameC (C.product [C.complex (1.5, ~2.0), C.complex (~0.5, 4.0)],
                         C.mul (C.complex (1.5, ~2.0), C.complex (~0.5, 4.0))))
      val () = Harness.check "sum and product fold from the left"
                 (sameC (C.sum [C.complex (1E16, 0.0), C.one, C.complex (~1E16, 0.0)],
                         C.add (C.add (C.complex (1E16, 0.0), C.one), C.complex (~1E16, 0.0)))
                  andalso
                  sameC (C.product [C.complex (1.5, ~2.0), C.i, C.complex (0.1, 0.3)],
                         C.mul (C.mul (C.complex (1.5, ~2.0), C.i), C.complex (0.1, 0.3))))

      val () = Harness.check "inv of an infinite number is 0"
                 (List.all
                    (fn w => sameC (C.inv (C.complex w), C.zero))
                    [(inf, 0.0), (~inf, 1.0), (2.0, inf), (inf, ~inf)])
      val () = Harness.check "inv of a NaN is NaN, infinite or not"
                 (C.isNaN (C.inv (C.complex (nan, inf)))
                  andalso C.isNaN (C.inv (C.complex (1.0, nan))))

      (* cot: the real part is tiny next to the imaginary part -+1 and used to
         be rounding noise for 17 < |Im z| <= 20. Checked on its own. *)
      fun cotRe name ((a, b), x) =
        Harness.check ("cot, real part: " ^ name)
          (relClose 1E~11 (C.re (C.cot (C.complex (a, b))), x))
      val () = cotRe "Im = -18.9" ((0.0701872310540111, ~18.92293254652877), 1.024803252988997E~17)
      val () = cotRe "1 + 19i" ((1.0, 19.0), 5.708810740546782E~17)
      val () = cotRe "1 + 20i" ((1.0, 20.0), 7.726035185161155E~18)
      val () = cotRe "1 + 21i" ((1.0, 21.0), 1.0456051600798202E~18)
      val () = cotRe "0.25 - 17.5i" ((0.25, ~17.5), 6.045667997391723E~16)
      val () = cotRe "1 + 0.5i" ((1.0, 0.5), 0.46411018634471496)
      val () = cotRe "1 + 0.75i" ((1.0, 0.75), 0.3284373797896195)
      val () = cotRe "-2 + 3i" ((~2.0, 3.0), 0.0037397103763369566)
      val () = closeMod 1E~13 "cot (1 + 0.5i)" (C.cot (C.complex (1.0, 0.5)),
                                                (0.46411018634471496, ~0.5998288666433423))
      val () = closeMod 1E~13 "cot (-2 + 3i)" (C.cot (C.complex (~2.0, 3.0)),
                                               (0.0037397103763369566, ~0.9967577965693583))
      val () = Harness.check "cot: real part continuous across |Im| = 20 and 1/2"
                 (relClose 1E~11 (C.re (C.cot (C.complex (1.0, 20.0))),
                                  C.re (C.cot (C.complex (1.0, 20.0 + pow2r ~48))))
                  andalso
                  relClose 1E~11 (C.re (C.cot (C.complex (1.0, 0.5))),
                                  C.re (C.cot (C.complex (1.0, 0.5 - pow2r ~54)))))
      val () = Harness.check "cot is odd and commutes with conj, all three ranges"
                 (List.all
                    (fn w =>
                       let val z = C.complex w
                       in nearC 1E~13 (C.cot (C.neg z), C.neg (C.cot z))
                          andalso nearC 1E~13 (C.cot (C.conj z), C.conj (C.cot z))
                       end)
                    [(1.0, 0.25), (1.0, 3.0), (1.0, 19.5), (1.0, 25.0), (~2.5, 0.75)])
      val () = Harness.check "cot of a tiny argument is its reciprocal"
                 (nearC 1E~13 (C.cot (C.complex (3E~200, ~4E~200)),
                               C.inv (C.complex (3E~200, ~4E~200))))
      val () = Harness.check "cot at Im = inf is -i"
                 (C.equal (C.cot (C.complex (1.0, inf)), C.complex (0.0, ~1.0)))
    in () end

  fun runMore () =
    ( docTests (); cutTests (); constantTests (); powerTests (); specialTests ()
    ; referenceTests (); accuracyTests (); fmtTests (); parseTests ()
    ; vectorTests (); propertyTests ()
    ; reviewPowIntTests (); reviewLogTests (); reviewTextTests ()
    ; reviewNoteTests () )

  fun run () = (Harness.reset (); runAll (); runMore (); Harness.run ())
end
