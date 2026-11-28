# MAD-NG CODE hand-over, 2026-11-28 (branch dev, nothing pushed)

## State
All work is committed on `dev`; unit tests `cd tests/utests ; ../../src/mad all.mad` give 18700/0
(TestMatch.testMatchFuncCOB4 is flaky, passes on rerun, no radiation). Build: `cd src && make -j -f Makefile`
(the user's native Makefile; Lua modules `src/madl_*.mad` are read at run time). Never push; the user releases.
Rules of the user: theory first (no fitted rule, no conclusion from one lattice); raise accuracy measures only for a
significant gain; every number with its context (relative/absolute, lattice, command, compared to what); measure
before concluding (median of >= 5 runs after warm-up, give min-max); one change per commit (message <= 240 chars,
explicit paths, no Co-Authored-By); long runs (29 examples, Intel chain) only on the user's signal.

## Commits of 2026-11-28 (src)
- 8222ae90, 299cc9b4, e933aaee, f65eefe7: R27, Euler-Maclaurin end correction of the DAMPING kicks (madl_synrad.mad
  srad_dcor/srad_dcors, mad_synrad.cpp srad_dcor/srad_dcorr), at the ends of a body with a dipole or solenoid field on
  the orbit and phi^2/12 >= 1e-6; exact backward (fixed point); option.noradcor (default false) disables it.
- 5d8d143f: damping kick before a slice takes the weight of that slice (non-uniform nslice); integrators set mflw.nlw.
- 69d13a20, affece5f, 494c5ac4: thick RF with Gauss-Legendre kicks (madl_symint.mad GLK, mad_dynmap.cpp
  mad_trk_slice_glk), RF keeps the requested method; option.nocavglk restores Yoshida (as PTC).
- 170873c0: minimum method from the splitting theory (madl_etrck.mad grd_method/grd_choose): gradient or higher kicks 4
  at least (linear optics integrands exact), phase of the gradient incl. exact map focusing, dipole kick rule; no class
  minimum.
- 1d6a4dee: logrange tostring as range.
- 00156360, f3ca3082, 943243ba: EXCITATION of the emittances (srad_emit): exact over each half slice with the body
  linear map (Van Loan, 12x12 mexp), Euler-Maclaurin up to l^4 when the focusing over the slice is negligible.
MANUAL (refman/help) documented all of them.

## Measured (twiss radiate, default)
- FCC-ee Z (examples/ex-fcc_ee, 1 slice): ex 9.65e-4 below its slice limit before 00156360, -5.5e-7 now.
- emit ring of doc/refman/source/mad_cmd_emit.rst (bends pi/4): ex vs Sands 5.56e-4 at 1 slice (limit 1.9e-5): the rest
  is the order-4 remainder of R27.
- Speed FCC-ee Z twiss, median of 5 (min-max), 3 rounds, machine loaded: release 1.1.14 norad 1.37-1.52 s, rad
  6.0-6.4 s (x4.3); HEAD norad 0.55-0.80 s, rad 1.42-1.74 s (x2.2-2.6). Run-to-run noise +-15% when loaded.

## Next, in this order (decided with the user)
1. PROFILE the cost of radiation in HEAD twiss (FCC-ee Z): cofind radiate vs not, one damap turn radiate vs not, twiss
   radiate vs not (script: scratch prof.mad idea: med() of 5 runs each). Find where the x2.4 goes (damping kicks in all
   passes, cofind iterations, srad_emit per kick: get1 + solves), then optimise; report numbers, let the user decide.
2. Reliable perf bisect (native Makefile, check each build succeeds, >= 7 runs, median) of the commits since 1.1.14.
3. Exact DAMPING integration (replace R27's l^2 term): the radiation kick stays separate from the element maps (user);
   corr = int over the half slice of (Dphi_u)^-1 k(phi_u(z)) du - aelw k(z), Gauss-Legendre 3-4 nodes, body flow of the
   point to 3rd order, (Dphi_u)^-1 = mexp(-G u); correction then has dx, dy; keep exact backward and Lua/C++ parity.
   Validate on the emit ring, testTwissEmit ring, FCC-ee vs slice limits, and measure the cost.
4. Long validation (29 examples, Intel chain, madchain on Mac) on the user's signal; then release (user).
Open: R5 LuaJIT crash on Intel (24/11) not reproduced; ex-lhc-f2002 timing; testTwissEdirEquivElec flaky.

## Profile of the radiation cost (done 2026-11-28, HEAD, FCC-ee Z, median of 5, 2 rounds)
cofind 0.157-0.172 s -> 0.572-0.611 s with radiation (x3.6: about 3-4 Newton passes instead of 1, the closed orbit
is non-zero with the energy sawtooth); ONE damap turn 0.160-0.172 -> 0.153-0.177 s (the damping kicks cost nothing
measurable); twiss 0.751-0.884 -> 1.560-1.683 s (+0.81 s = cofind +0.43 s + about +0.38 s in the twiss pass, i.e. the
excitation accumulation srad_emit per kick: get1 + A1:solve + Van Loan/E-M, about 2.3 damap turns).
Targets: (a) cofind with radiation: better start (orbit of the previous search, or predicted stop copred), fewer passes;
(b) srad_emit: avoid per-kick 6x6 get1/solve (accumulate in the propagated frame, or cache per element).
