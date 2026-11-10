(* A mode deep under its potential barrier: l = m = 40 for the circular orbit at r0 = 9 Sqrt[11]/5 with a = 3/5.
   The MST series lose about 100 digits to cancellation and amplify an error in nu by about 27 digits, so the
   result is only right if nu is recomputed at the padded precision. The logarithmic derivative of the "In"
   solution at r0 is real (the mode sits under a 24-digit barrier); reference from a 320-digit evaluation. *)
VerificationTest[
  Module[{aa = 6/10, r0 = 9 Sqrt[11]/5, Om, R, v},
    Om = 1/(r0^(3/2) + aa);
    R = TeukolskyRadial[0, 40, 40, N[aa, 80], N[40 Om, 80]]["In"];
    v = R'[N[r0, 80]]/R[N[r0, 80]];
    {Abs[Re[v]/7.28778025417069399615869085427167465392 - 1] < 10^-30, Abs[Im[v]] < 10^-30, Precision[v] > 70}
  ],
  {True, True, True},
  TestID -> "High-l mode under the potential barrier at 80 digits"
]

(* A mode for which the recurrence for the MST coefficients silently yields the wrong solution below about
   300 digits: l = 36, m = 2, omega = 3 at a = 3/5. The Wronskian check catches it and raises the working
   precision (80 -> 160 -> 320; about 90 s). Reference from a checked evaluation (Wronskian identity to 1e-78). *)
VerificationTest[
  Module[{aa = 6/10, r0 = 9 Sqrt[11]/5, R, r, G},
    R = TeukolskyRadial[0, 36, 2, N[aa, 80], N[3, 80]];
    r = N[r0, 80];
    G = -R["In"][r] R["Up"][r]/(2 I 3 R["In"]["Amplitudes"]["Incidence"]);
    (* G has a small imaginary part (2e-14 relative), so the real part is compared *)
    Abs[Re[G]/0.0034919644133859045660219331138202791577813 - 1] < 10^-25
  ],
  True,
  TestID -> "Wronskian check raises the working precision for l = 36, m = 2, omega = 3"
]

(* at 24 digits the same mode needs little padding and was wrong by O(1) with no message; high-l modes are now
   always checked, and what the retries cannot repair is flagged *)
VerificationTest[
  AssociationQ[TeukolskyRadial[0, 36, 2, N[3/5, 24], N[3, 24]]],
  True,
  {TeukolskyRadial::acc},
  TestID -> "The l = 36 mode at 24 digits is flagged"
]

(* The same mode at the negative frequency (m = -2, omega = -3): the MST series and amplitudes are evaluated at
   the conjugate partner, and the padding raised by the Wronskian check has to reach them there. G is the
   complex conjugate of the one above, so its real part is the same reference. *)
VerificationTest[
  Module[{aa = 6/10, r0 = 9 Sqrt[11]/5, R, r, G},
    R = TeukolskyRadial[0, 36, -2, N[aa, 80], N[-3, 80]];
    r = N[r0, 80];
    G = -R["In"][r] R["Up"][r]/(2 I (-3) R["In"]["Amplitudes"]["Incidence"]);
    Abs[Re[G]/0.0034919644133859045660219331138202791577813 - 1] < 10^-25
  ],
  True,
  TestID -> "Wronskian check repairs the negative-frequency partner of the l = 36 mode"
]

(* The eigenvalue refined at the padded precision must belong to the same spheroidicity as the padded series:
   a omega formed in machine arithmetic before padding differs at 1e-16, which this mode amplifies to 3e-11 in
   the MST "Up" solution at the padded precisions where that shows (s = 2, l = 4, m = 2, omega = 5) *)
VerificationTest[
  Module[{R, R60, xs = {3.6, 4., 5.}},
    R = TeukolskyRadial[2, 4, 2, 0.6, 5., Method -> "MST"];
    R60 = TeukolskyRadial[2, 4, 2, SetPrecision[0.6, 60], SetPrecision[5., 60], Method -> "MST"];
    R["Up"] /@ xs;   (* first pass, which fills the padding caches *)
    Max[Abs[(R["Up"] /@ xs)/(R60["Up"][SetPrecision[#, 60]] & /@ xs) - 1]] < 10^-13
  ],
  True,
  TestID -> "Machine-precision MST Up is consistent with the refined eigenvalue"
]

(* low-frequency high-l modes (a self-force sum) are not checked: no padding is set for them *)
VerificationTest[
  (TeukolskyRadial[0, 20, 20, N[0, 50], N[20/14^(3/2), 50]];
   KeyExistsQ[Teukolsky`MST`MST`Private`$modePadding, Teukolsky`MST`MST`Private`paddingKey[0, 20, 20, N[0, 50], 2 N[20/14^(3/2), 50]]]),
  False,
  TestID -> "Low-frequency high-l modes are not recomputed"
]

(* A mode deep under its potential barrier at the particle: s = -2, l = m = 19 on the circular orbit with
   Omega = (413/2000)^(3/2) at a = 1e-6, 28 digits (r0 = 4.84; the MST series lose 77 digits there). A first
   pass of the "In" series at the working precision under-reports that loss (10 digits), so that, started there,
   the evaluation stopped at 38 digits with R_in wrong by 1.2% and full tracked precision. That happened whenever
   the bounded loss cache was emptied between the "Up" and the "In" evaluation at the particle, i.e. when it held
   48 or 49 entries on entry, and gave a flux to infinity wrong by 2.4% depending on what had been computed
   before. Reference flux from a 48-digit evaluation. *)
VerificationTest[
  Module[{Om = SetPrecision[413/2000, 28]^(3/2), aa = SetPrecision[10^-6, 28], orbit, flux},
    orbit = KerrGeoOrbit[aa, (1/Om - aa)^(2/3), 0, 1];
    Teukolsky`MST`MST`Private`$lossCache = Association[Table[{"filler", i} -> 0, {i, 48}]];
    flux = TeukolskyPointParticleMode[-2, 19, 19, 0, 0, orbit]["Fluxes"]["Energy"]["\[ScriptCapitalI]"];
    Abs[flux/3.433198925502557915418871407`20*^-11 - 1] < 10^-12
  ],
  True,
  TestID -> "Flux of a mode under the barrier does not depend on the state of the loss cache"
]

(* the losses measured by the Wronskian check of TeukolskyRadial go with the radial functions, so that they are
   evaluated correctly at the particle with the loss cache empty; without them (as a function built without the
   check would be) the first evaluation at the particle is wrong, and the Wronskian check of the source
   convolution at the particle detects it and repairs it with more working precision *)
VerificationTest[
  Module[{Om = SetPrecision[413/2000, 28]^(3/2), aa = SetPrecision[10^-6, 28], orbit, r0, R, R0, ref, strip, empty},
    orbit = KerrGeoOrbit[aa, (1/Om - aa)^(2/3), 0, 1];
    r0 = orbit["p"];
    R = TeukolskyPointParticleMode[-2, 19, 19, 0, 0, orbit]["RadialFunctions"];
    ref = TeukolskyRadial[-2, 19, 19, SetPrecision[aa, 60], SetPrecision[19 Om, 60], WorkingPrecision -> 58]["In"][SetPrecision[r0, 60], {0, 1}];
    strip = Function[F, TeukolskyRadialFunction @@ Append[Most[List @@ F], Append[Last[F], "RadialFunction" -> Take[Last[F]["RadialFunction"], 9]]]];
    R0 = strip /@ R;
    empty = Function[Teukolsky`MST`MST`Private`$lossCache = <||>];
    {Length[R["In"][[-1]]["RadialFunction"]] > 9,
     empty[]; Max[Abs[R["In"][r0, {0, 1}]/ref - 1]] < 10^-20,
     empty[]; Max[Abs[Teukolsky`ConvolveSource`Private`checkedRadial[R0, r0]["In"]/ref - 1]] < 10^-20}
  ],
  {True, True, True},
  TestID -> "Radial functions under the barrier are right at the particle without the loss cache"
]

(* The padding a Wronskian check sets for a mode goes with its radial functions, which are evaluated lazily:
   they keep it when the mode has been evicted from the bounded table of paddings by then *)
VerificationTest[
  Module[{aa = N[1/2, 32], w = N[1/2, 32], R, carried},
    Teukolsky`MST`MST`Private`setModePadding[-2, 2, 2, aa, 2 w, 40];
    R = TeukolskyRadial[-2, 2, 2, aa, w];
    carried = Last[R["In"][[-1]]["RadialFunction"]]["ModePadding"];
    Teukolsky`MST`MST`Private`$modePadding = <||>;
    R["In"][N[5, 32]];
    {carried, Teukolsky`MST`MST`Private`$lastPaddingPrecision >= 32 + 40}
  ],
  {40, True},
  TestID -> "Radial functions keep the padding of their mode"
]

(* the bounded caches evict their oldest entry for a new key, and none for a key they hold *)
VerificationTest[
  Module[{c = <||>},
    Do[Teukolsky`MST`MST`Private`boundedInsert[c, i, i], {i, 60}];
    Teukolsky`MST`MST`Private`boundedInsert[c, 30, 0];
    {Length[c], First[Keys[c]], Last[Keys[c]], c[30]}
  ],
  {50, 11, 60, 0},
  TestID -> "Bounded caches evict their oldest entry"
]
