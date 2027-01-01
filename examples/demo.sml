(* demo.sml

   A tiny tour of the `Complex` library: Euler's identity, roots of unity,
   integer powers, logarithms, and text output and input. Build and run with
   `make example`. *)

structure C = Complex

val pi = Math.pi

fun line s = print (s ^ "\n")

(* The n complex n-th roots of unity: exp(2*pi*i*k/n), k = 0 .. n-1. *)
fun rootsOfUnity n =
  List.tabulate
    (n, fn k => C.exp (C.complex (0.0, 2.0 * pi * real k / real n)))

val () = line "Euler's identity:"
val () = line ("  exp(i*pi) = " ^ C.toString (C.exp (C.complex (0.0, pi))))

val () = line ""
val () = line "Fifth roots of unity:"
val () =
  List.app
    (fn z => line ("  " ^ C.toString z))
    (rootsOfUnity 5)

val () = line ""
val () = line ("Their sum = "
               ^ C.toString
                   (List.foldl C.add (C.complex (0.0, 0.0)) (rootsOfUnity 5)))

val () = line ""
val () = line "Trigonometry of i:"
val i = C.complex (0.0, 1.0)
val () = line ("  sin(i) = " ^ C.toString (C.sin i))
val () = line ("  cos(i) = " ^ C.toString (C.cos i))
val () = line ("  atan(1) = " ^ C.toString (C.atan (C.complex (1.0, 0.0))))

val () = line ""
val () = line "Cube roots of 8:"
val () = List.app (fn z => line ("  " ^ C.toString z)) (C.nthRoots (C.complex (8.0, 0.0), 3))

(* ---- constants, integer powers, logarithms ---- *)

val () = line ""
val () = line "Integer powers (exact, by repeated squaring):"
val onePlusI = C.add (C.one, C.i)
val () = line ("  (1 + i)^8  = " ^ C.toString (C.powInt (onePlusI, 8)))
val () = line ("  (1 + i)^-2 = " ^ C.toString (C.powInt (onePlusI, ~2)))
val () = line ("  i^1001     = " ^ C.toString (C.powInt (C.i, 1001)))
val gen = C.fmt (StringCvt.GEN (SOME 6))
val () = line ("  2^-1050    = " ^ gen (C.powInt (C.fromReal 2.0, ~1050))
               ^ "   (exact, although 2^1050 overflows)")
val () = line ("  2^-2000    = " ^ gen (C.powInt (C.fromReal 2.0, ~2000)))

val () = line ""
val () = line "Sum and product of the cube roots of 8:"
val cubeRoots = C.nthRoots (C.fromReal 8.0, 3)
val () = line ("  sum     = " ^ C.toString (C.sum cubeRoots))
val () = line ("  product = " ^ C.toString (C.product cubeRoots))
val () = line ("  principal root only: " ^ C.toString (C.nthRoot (C.fromReal 8.0, 3)))

val () = line ""
val () = line "Logarithms and small arguments:"
val () = line ("  log2 (1024)  = " ^ C.toString (C.log2 (C.fromReal 1024.0)))
val () = line ("  log10 (-100) = " ^ C.toString (C.log10 (C.fromReal ~100.0)))
val tiny = C.complex (1E~17, 2E~17)
val sci = C.fmt (StringCvt.SCI (SOME 6))
val () = line ("  exp z - 1    = " ^ sci (C.sub (C.exp tiny, C.one)) ^ "   (z = 1E-17 + 2E-17i)")
val () = line ("  expm1 z      = " ^ sci (C.expm1 tiny))
val () = line ("  log1p z      = " ^ sci (C.log1p tiny))
val nearOne = C.complex (~1.0, 1.0 / 134217728.0)
val () = line ("  ln w         = " ^ sci (C.ln nearOne) ^ "   (w = -1 + 2^-27 i, |w| rounds to 1)")
val () = line ("  log2 w       = " ^ sci (C.log2 nearOne))

(* ---- text: fmt in every layout, and reading back ---- *)

val () = line ""
val () = line "One number, every format:"
val w = C.complex (1234.5, ~0.000123)
val () =
  List.app
    (fn (name, spec) => line ("  " ^ name ^ C.fmt spec w))
    [("FIX 2 : ", StringCvt.FIX (SOME 2)),
     ("SCI 3 : ", StringCvt.SCI (SOME 3)),
     ("GEN 6 : ", StringCvt.GEN (SOME 6)),
     ("EXACT : ", StringCvt.EXACT)]

val () = line ("  EXACT, 2^-24: " ^ C.fmt StringCvt.EXACT (C.fromReal (1.0 / 16777216.0)))

val () = line ""
val () = line "Parsing:"
fun parse s =
  line ("  " ^ StringCvt.padRight #" " 14 ("\"" ^ s ^ "\"") ^ " -> "
        ^ (case C.fromString s of
               SOME z => C.fmt (StringCvt.GEN NONE) z
             | NONE => "rejected"))
val () = List.app parse ["3 + 4i", "-2.5e-3i", "1e3", "-i", "1 - infi", "1 + 2", "2 i"]

val () = line ""
val () = line "EXACT output reads back bit for bit:"
val third = C.complex (1.0 / 3.0, ~2.0 / 3.0)
val text = C.fmt StringCvt.EXACT third
val () = line ("  " ^ text ^ " -> "
               ^ (case C.fromString text of
                      SOME z => if C.equal (z, third) then "same value" else "different value"
                    | NONE => "rejected"))
