# sml-complex

[![CI](https://github.com/sjqtentacles/sml-complex/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-complex/actions/workflows/ci.yml)

Complex numbers over `real` in pure Standard ML. A small, dependency-free
`structure Complex :> COMPLEX` with the field operations plus the principal
branches of `exp`, `ln`, `sqrt`, `pow`, the trigonometric / hyperbolic
functions and their inverses, `nthRoots`, conversions to and from polar
form, exact integer powers, `expm1`/`log1p`, and text output and input
(`fmt`, `scan`, `fromString`) that is correctly rounded and identical on every
compiler. Builds and tests with both **MLton** and **Poly/ML**.

The representation is abstract: build values with `complex` or `fromPolar`,
inspect them with `re`/`im` or `toPolar`. Everything is pure and deterministic
(no FFI, threads, or clock), so the two compilers produce byte-identical test
output. The transcendental functions call the platform's `Math` library and
can differ in the last bit between compilers and platforms (the tests compare
them with tolerances); `fmt`, `scan`, `fromString` and the exact results of
`powInt` and `log2` use only integer and basic IEEE arithmetic and do not.

## Usage

```sml
val z = Complex.complex (3.0, 4.0)     (* 3 + 4i              *)
val m = Complex.abs z                  (* 5.0  (modulus)      *)
val a = Complex.arg z                  (* atan2 (4, 3)        *)

(* Euler's identity: exp(i*pi) = ~1 (+ rounding) *)
val e = Complex.exp (Complex.complex (0.0, Math.pi))
val () = print (Complex.toString e ^ "\n")   (* -1.000000 + 0.000000i *)

(* z^w via exp (w * ln z) *)
val w = Complex.pow (z, Complex.complex (2.0, 0.0))   (* z^2 = z*z *)

(* Integer powers are exact where the products are *)
val p = Complex.powInt (Complex.add (Complex.one, Complex.i), 8)   (* 16 + 0i *)

(* Formatting: any StringCvt.realfmt, same bytes under MLton and Poly/ML *)
val s1 = Complex.fmt (StringCvt.FIX (SOME 2)) z   (* "3.00 + 4.00i" *)
val s2 = Complex.fmt (StringCvt.GEN NONE) z       (* "3 + 4i"       *)
val s3 = Complex.fmt StringCvt.EXACT z            (* "0.3E1 + 0.4E1i" *)

(* Parsing: the whole string must be a complex number *)
val SOME q = Complex.fromString "1.5 - 2i"        (* 1.5 - 2i *)
val NONE   = Complex.fromString "1.5 - 2"         (* operator without an i *)
val SOME r = Complex.fromString s3                (* EXACT reads back bit for bit *)
```

## API (`signature COMPLEX`)

```sml
type t
val complex   : real * real -> t
val re        : t -> real
val im        : t -> real
val conj      : t -> t
val abs       : t -> real                       (* modulus |z|        *)
val arg       : t -> real                       (* argument, (~pi,pi] *)
val add       : t * t -> t
val sub       : t * t -> t
val mul       : t * t -> t
val divide    : t * t -> t
val scale     : real * t -> t
val exp       : t -> t
val ln        : t -> t
val sqrt      : t -> t                           (* principal root     *)
val pow       : t * t -> t
val sin       : t -> t
val cos       : t -> t
val tan       : t -> t
val sinh      : t -> t
val cosh      : t -> t
val tanh      : t -> t
val asin      : t -> t                           (* principal branches *)
val acos      : t -> t
val atan      : t -> t
val asinh     : t -> t
val acosh     : t -> t
val atanh     : t -> t
val nthRoots  : t * int -> t list                (* the n n-th roots   *)
val fromPolar : {r : real, theta : real} -> t
val toPolar   : t -> {r : real, theta : real}
val toString  : t -> string

(* constants, conversions, predicates *)
val zero      : t
val one       : t
val i         : t
val fromReal  : real -> t
val toPair    : t -> real * real
val neg       : t -> t
val inv       : t -> t                           (* 1 / z              *)
val norm      : t -> real                        (* squared modulus    *)
val cis       : real -> t                        (* cos t + i sin t    *)
val isNaN     : t -> bool
val isFinite  : t -> bool
val equal     : t * t -> bool                    (* Real.== on both parts *)
val approxEq  : real -> t * t -> bool            (* |z - w| <= tol     *)
val compare   : t * t -> order                   (* lexicographic, re then im *)
val sum       : t list -> t
val product   : t list -> t

(* further powers and logarithms *)
val powInt    : t * int -> t                     (* repeated squaring  *)
val powReal   : t * real -> t
val log10     : t -> t
val log2      : t -> t
val logBase   : t * t -> t                       (* logBase (b, z) = ln z / ln b *)
val expm1     : t -> t                           (* exp z - 1, accurate near 0 *)
val log1p     : t -> t                           (* ln (1 + z), accurate near 0 *)
val sec       : t -> t
val csc       : t -> t
val cot       : t -> t
val nthRoot   : t * int -> t                     (* principal n-th root *)

(* text *)
val fmt        : StringCvt.realfmt -> t -> string
val scan       : (char, 'a) StringCvt.reader -> (t, 'a) StringCvt.reader
val fromString : string -> t option
```

The transcendentals use the standard principal-branch definitions:
`exp (a + bi) = e^a (cos b + i sin b)`, `ln z = ln |z| + i arg z`, principal
`sqrt`, and `pow (z, w) = exp (w * ln z)` (with `pow (z, 0) = 1`, and
`pow (0, w) = 0` when `Re w > 0`). The trig and hyperbolic functions
follow the usual identities (e.g. `sin (a + bi) = sin a cosh b + i cos a sinh b`,
`sinh (a + bi) = sinh a cos b + i cosh a sin b`); the inverses use the principal
branches (`asin z = -i ln (iz + sqrt (1 - z^2))`, `acos z = pi/2 - asin z`,
`atan z = (i/2)(ln (1 - iz) - ln (1 + iz))`, the analogous inverse hyperbolic
forms, and `acosh z = ln (z + sqrt (z + 1) * sqrt (z - 1))`). These formulas define
the values; the implementation uses equivalent ones that stay accurate for tiny
and huge arguments. `toString` prints 6 correctly rounded decimals at any
magnitude, and `nan` / `inf` / `-inf` for non-finite components. `nthRoots (z, n)` returns the `n` solutions of `w^n = z`
(distinct when `z` is nonzero), and `nthRoot (z, n)` only the principal one.

**Signed zeros and branch cuts.** `arg (a + bi)` is `Math.atan2 (b, a)`, so on
the negative real axis an imaginary part of `~0.0` gives `~pi` instead of `pi`;
`ln`, `sqrt`, `pow` and `acosh` follow it (`sqrt (-4 + 0i) = 2i`,
`sqrt (-4 - 0i) = -2i`). The other inverses ignore the sign of a zero and fix
each cut by formula: for `asin`, `acos` and `atanh` the cut `x > 1` is
continuous with the lower half-plane and `x < -1` with the upper one
(`asin 2 = pi/2 - 1.3170i`); for `atan` and `asinh` the cut `y > 1` is
continuous with the right half-plane and `y < -1` with the left one. This is
the Common Lisp convention, not C99 Annex G's signed-zero one.

**Powers and logarithms.** `powInt (z, n)` multiplies (`powInt (2, 10)` is
exactly 1024, where `pow` rounds). A negative `n` is the reciprocal, taken
before the power when the power itself would leave the range of `real`, so
`powInt (2, ~1050)` is exactly `2^-1050`, a result too small is 0 and one too
large is infinite, never NaN for a finite nonzero `z`.
`powReal (z, x)` is the principal `|z|^x e^(i x arg z)`. `log2` of a power of
two is exact. `log2`, `log10`, `logBase` and `log1p` keep an accurate real
part where `|z|` (for `log1p`: `|1 + z|`) is within rounding of 1, and a
finite one where `|z|` overflows; `ln` does neither. `expm1` and `log1p` keep
the digits of a small argument that `exp z - 1` and `ln (1 + z)` lose, and
`sec`/`csc`/`cot` tend to their limits for large `|Im z|` where `cos` and
`sin` overflow. `sum [z]` and `product [z]` are `z` itself; `nthRoot` is
`equal` to `hd o nthRoots` and, unlike it, keeps the sign of a zero imaginary
part.

**Text.** `fmt spec z` lays both components out as `Real.fmt spec` would,
joined like `toString`, with `-` for every minus sign:

| `spec` | `fmt spec (complex (1234.5, ~0.000123))` |
|--------|------------------------------------------|
| `FIX (SOME 2)` | `1234.50 + 0.00i` |
| `SCI (SOME 3)` | `1.234E3 - 1.230E-4i` |
| `GEN (SOME 6)` | `1234.5 - 0.000123i` |
| `EXACT` | `0.12345E4 - 0.123E-3i` |

Digits come from exact integer arithmetic on the binary value (ties to even),
not from `Real.fmt`, so the text is correctly rounded and the same bytes under
MLton and Poly/ML. `FIX NONE` equals `toString`; `GEN` drops trailing zeros and
switches to an exponent below 1E-4 or at `10^n`, like C's `%g`; `EXACT` prints
the fewest digits that read back as the same real (the same digits as
CPython's `repr`). A negative digit count raises `Size` for every value.

`scan` and `fromString` read `a`, `bi`, `i`, `-i`, `a+bi` and `a - bi`, with
optional spaces around the operator, `-` or `~` as a minus sign, and
`inf`/`infinity`/`nan` in any letter case. Decimal-to-binary conversion is
exact as well, for any number of digits and in linear time, so `fromString (fmt StringCvt.EXACT z)` is `z` bit for bit and
`fromString (toString z)` is `z` to the printed 6 decimals. `fromString`
accepts only a whole string (surrounding whitespace aside); `scan` stops at the
end of the number but rejects an operator that no imaginary part follows
(`"1 + 2"` is `NONE`, not `1`).

## Building and testing

```
make test       # build + run the suite under MLton
make test-poly  # build + run the suite under Poly/ML
make all-tests  # both compilers
make example    # build + run examples/demo.sml
make clean      # remove bin/
```

Both compilers run the same strict-TDD suite (`test/test.sml`), which uses an
explicit epsilon tolerance (`approx`/`approxC`, `eps = 1e-9`) since the library
is built on floating-point `real`. Highlights:

- **Euler's identity:** `exp(i*pi) ~= ~1`.
- **Polar multiplication:** `mul` agrees with multiplying moduli and adding
  arguments.
- **Roots of unity:** the `n` values `exp(2*pi*i*k/n)` sum to `~= 0`
  (`n = 3, 5, 8`).
- **Inverses/identities:** `sqrt(z)^2 ~= z`, `ln(exp z) ~= z`, and the
  `conj`/`abs`/`arg` identities.
- **Trig/hyperbolic:** the Pythagorean identity `sin^2 z + cos^2 z = 1`,
  `cosh^2 z - sinh^2 z = 1`, canonical values (`sin i = i sinh 1`,
  `cos i = cosh 1`), and round-trips `asin(sin z) ~= z`, `atanh(tanh z) ~= z`.
- **Roots:** every value of `nthRoots (z, n)` raised to the `n`-th power
  returns `z` (`n = 1 .. 12`), and the `n` roots sum to `~= 0`.
- **Reference values:** all 16 transcendental functions and the newer
  `sec`/`csc`/`cot`/`log2`/`log10`/`expm1`/`log1p`/`powReal`/`nthRoot` at 12
  points (every quadrant, both axes), computed with mpmath at 40 digits and
  cross-checked against CPython's `cmath`.
- **Branch cuts:** both zero signs on every cut, and continuity with the side
  the cut belongs to.
- **Text:** `fmt` in 13 format settings against CPython's correctly rounded
  `%f`/`%e`/`%g`/`repr`; 60 decimal strings (subnormals, halfway cases, long
  digit runs) against CPython's `float`; accepted and rejected input forms.
- **Properties (sml-check):** `divide`/`mul`, `exp (a + b)`, `sqrt z * sqrt z`,
  `f (f^-1 z) = z` for the six inverses, `powInt` laws, and the text round
  trips, over components from `1E-320` to `1E306`.
- **Edges:** negative integer powers whose positive power overflows or
  underflows; logarithms within rounding of `|z| = 1` and at an overflowing
  modulus; the real part of `cot` for large `|Im z|`; `EXACT` digits at powers
  of two; inputs of a million digits, with the deciding digit far beyond the
  precision of a `real`.

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT
