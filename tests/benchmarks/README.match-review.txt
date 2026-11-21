Match review: direct mflw and one-pass curvature experiments
==========================================================

Status
------
Latest decision (2026-11-21): keep current defaults. See matching-examples-results.txt
and matching-final-results.json for the completed 29-script production sweep.
All scripts now finish; the former wall-time cutoffs were premature. Phase8
supersedes earlier Hermite performance claims below, which remain historical.

These are research benchmarks, not the final user interface. In particular,
env.__var.endpoint is an internal data protocol used by the benchmark adapter.
Users must not have to write a physical curvature callback. The normal match
defaults do not enable this experiment. No Git push is part of this work.

The authoritative code and measurements are in this repository. Full history,
rejected ideas, measurements, limitations and remaining work are recorded in
match-review.json. Private source snapshots are build artifacts only.

Validated building blocks
-------------------------
1. Evaluate optical functions as TPSA directly from mflw using optfun, with the
   same frame and normalization reference as Twiss. MTable is not used to
   transport derivatives. clic-mflow-check compares values and first derivatives
   with the previous MTable/trkopt route at two physical states.
2. The model initially contains a user-owned reserved parameter. Its name is not
   imposed; CURV_KNOB changes the example name. Original knobs may remain order 1;
   the reserved parameter is order 2. The descriptor never changes during match.
   The physical field buffers must also support order 2; the compact example
   creates them with an explicit zero term in the reserved parameter.
3. Before the usual evaluation, the adapter puts the known previous-step
   direction into the reserved parameter coefficients. The same evaluation
   returns residuals, their Jacobian and their second derivative along that step.
   No additional Twiss is performed for curvature.
4. A minimum Frobenius norm rank-one update imposes this measured endpoint
   curvature on the existing symmetric Broyden history. Curvature along the NEXT
   search direction is still estimated, not measured exactly.

Reproducing the experiments
--------------------------
Build an independent MAD executable from the current committed sources; do not
replace the owner's executable. Set private_mad to its absolute path below.

From examples/ex-clic-ffs-match:
  "$private_mad" ../../tests/benchmarks/clic-mflow-check.mad
  CURV_COMPACT=1 CURV_KNOB=probe "$private_mad" ../../tests/benchmarks/clic-onepass-check.mad
  CURV_DATA=compact CURV_FMIN=1e-10 "$private_mad" ../../tests/benchmarks/clic-mflow-match.mad

Compare CURV_DATA=plain (first derivatives), compact-base (reserved parameter
present but unused) and compact (one-pass curvature). CURV_METHOD selects
LD_JACOBIAN or LD_LMDIF. Rotate the order of three independent process runs.
CPU includes match, physics and extraction, excluding lattice loading, target
construction and independent scalar validation. Every regular evaluation is
counted. Dense modes history2/endpoint are algorithm oracles, not timing claims.

From examples/ex-lhc-match:
  CURV_DATA=onepass "$private_mad" ../../tests/benchmarks/lhc-mflow-match.mad

Compare plain/reserved/onepass, both methods and both beams. Because the orbit
depends on the knobs, these references cover total order 2 for the Jacobian and
3 for second derivatives. Do not restore the discarded mo=1 comparison or ignore
its order warnings. The added physical order is part of the computational cost.

From the repository root:
  "$private_mad" tests/benchmarks/match-endpoint.mad

This numerical corpus has 30 starts from ten residual families. Its root count
uses max(abs(residual)) < 1e-7, evaluated independently with scalars. It is not a
comparison against the MINPACK solver or a certification of global minima. Its
CPU timings are not suitable for cross-variant claims because warm-up is shared.

Current decision
----------------
Keep existing defaults. The unchanged-example sweep does not confirm a call gain
for Hermite: five completed active solves use 63 -> 67 evaluations. Of 29 scripts,
25 finish on both variants, four exceed the initial 180-second budget. FD and
unsupported paths are controls, not positive evidence for the new curvature.
The earlier direct/corpus timings below are historical: captured residual state
was fixed in phase8. Pointwise analytic/direct-mflw checks remain separate.

Next work
---------
Validate broader physical problems and robustness. Then integrate a simple
automatic user path based on existing damap metadata, variable accessors and
mflw observables. No descriptor extension, derivative MTable, extra curvature
Twiss or required user-written physical callback. The general binding and
multi-point collection are not yet implemented by these benchmark adapters.

No-u alternative (phase 7)
--------------------------
CURV_DATA=interpolated in clic-mflow-match.mad and lhc-mflow-match.mad uses
exactly the plain descriptor and orders. With s=x1-x0, raw residuals r0,r1
and Jacobians J0,J1, cubic Hermite interpolation gives endpoint curvature
  q1 = 6*(r0-r1) + 2*J0*s + 4*J1*s.
This is exact for cubic residuals along s; otherwise it is an estimate, with
cancellation possible for small steps. It needs no reserved knob or extra Twiss.
residual-hermite-check.mad checks both endpoints against analytic Hessians.
match-tpsa.mad also compares TPSA-Hermite against TPSA-secant on FODO.

Three separate CLIC runs per mode give the same calls each time: Jacobian
23 -> 13; LMDIF 19 -> 16. CPU medians are recorded in match-review.json.
FODO stays at 5 calls, LHC tune trims at 3 calls for both methods/beams.
The numerical corpus now includes plain/interpolated modes. At the default
500-call budget Jacobian finds 28/30 roots vs 29/30. ENDPOINT_MAXCALL=2000
shows the missing case converges at 634 calls vs 474 for plain. With that budget
both find 29/30, aggregate calls 1386 -> 1276. LMDIF finds 29/30 in both modes
but aggregate calls increase 805 -> 958. These results do not justify a default
change. The earlier reserved-parameter experiments above remain controls.

No automatic production binding was added. The endpoint input remains internal
benchmark metadata; users are not asked to implement a physical callback.
Two additional solver guards were evaluated without sufficient benefit and
reverted; negative results and limitations are in phase7 of match-review.json.

Important correction (phase 8, 2026-11-21)
-----------------------------------------
Previous phase6/7 corpus and direct-mflw optimization figures must be rechecked.
The benchmark callbacks captured the latest TPSA residuals even when match
restored an earlier result after a rejected step. They now read point.tpsa
and point.direction from their own command result. Production src is unchanged.
At budget2000 the corrected corpus gives Jacobian plain/Hermite 29/30 roots,
1710/993 calls; LMDIF 29/30 roots, 921/2051 calls. This supersedes the old totals.

Whole-example comparison (writes only into --out, use a private executable):
  python3 tests/benchmarks/broad_examples.py --repo /absolute/repo \
    --mad /absolute/private/mad --out /absolute/private/results --timeout 180
The runner copies example input directories, preserves original assertions and
settings, alternates variant order, and saves logs/results.json after each run.
The benchmark adapter wraps the existing supplied Jacobian using debug hooks;
no production source is replaced. A timeout is incomplete, not solver failure.
Passing an example without physical assertions is execution coverage only.

Latest whole-example results
----------------------------
See matching-examples-results.txt for the complete table and decision, and the
JSON companion for per-solve residuals, statuses, times and source hashes.
--resume --retry-timeouts --select f2002_paper --timeout 600 retries that study
without rerunning completed controls; old logs are preserved.

User decision (2026-11-21)
-------------------------
Priority: reach an acceptable physical solution, then reduce evaluations and/or
time at comparable quality. Keep both cost metrics for future TPSA changes.
Validated fixes and measured prototypes are committed; no further production
curvature default has demonstrated a practical improvement in this sweep.
Preserve FCC-ee booster and second-order chromaticity as named future references:
both use 6 evaluations in each variant; Hermite gives smaller final penalties.
Rerun after parametric TPSA optimization with unchanged physical setup and
tolerances; repeat timing before deciding whether the tradeoff has changed.

f2002-nopar: resolved diagnostic (phase 9)
----------------------------------------
The original XTOL result is the bounded least-squares optimum, not a solver bug.
With the original +/-60 bounds, the residual tolerances are incompatible.
On the centered orbit, the degree-four octupole response is affine by order
counting; native midpoint/basis/optimum evaluations validate this model.
The original penalty 226.10579436526 matches the certified affine minimum
226.10579436527 and a new native evaluation 226.10579436529.
The normalized KKT violation is 1.3e-13. A separating functional has minimum
1.0838e7 over the magnet box, above its maximum4.2570e6 over the tolerance box.

Reproduce from a PRIVATE copy of examples/ex-lhc-f2002 (writes A_IP* there):
  AFFINE_DUMP=/absolute/private/model.txt /absolute/private/mad -q \
    /absolute/repo/tests/benchmarks/match-f2002-affine.mad ex-lhc-f2002-nopar.mad
This is a twenty-evaluation diagnostic. It deliberately stops the original
optimizer after constructing/verifying the model; it does not change the source
example, its bounds or target tolerances.

Unused PCA work in supplied-J Jacobian
---------------------------------------
LD_JACOBIAN does not consume the PCA projection when its Jacobian is supplied.
Skip only that analysis; retain it for FD (including debug FD) and LMDIF.
Both builds pass114 match unit tests. Unchanged CLIC and FODO-trkopt examples
have identical calls/status/residuals and pass their original physical checks.
match-pca-cost.mad is an algebra-only control:1000 linear32x64 solves still
use2000 commands, but unused PCA analyses drop1000->0. Three-run CPU medians
0.916->0.455s do NOT imply a2x speedup for physical matching or Twiss.

Confirmed NLopt interface bug: partial rstp
-----------------------------------------
Setting rstp on one variable and leaving another automatic failed before any
physics call: INVALID_ARGS, zero step size. The relative FD vector was also
used as an NLopt initial-step vector, whose entries must all be nonzero.
Lua now leaves initial steps automatic for a partial vector, while preserving
the original FD settings and fully specified vectors. No C or new user option.
The supported SLSQP regression now solves in6calls; all115 match tests pass.

Confirmed custom-cost derivative-dispatch bug
--------------------------------------------
With objective.exec, the auto/false grad setting suppressed a separate supplied
jacobian callback. SLSQP could return an infeasible point; LBFGS could report
SUCCESS at the initial point because its supplied gradient was never invoked.
Supplied callbacks now enable derivative requests without extra FD calls.
Constrained control: x1.4,F.36,infeasible -> x1,F1,feasible constrained minimum.
Unconstrained control: x2,F1,false SUCCESS -> x1,F0,FMIN. All117 match tests pass.
EXAMPLE_METHOD=LD_JACOBIAN|LD_LMDIF lets the benchmark driver select an existing
method without rewriting physical scripts; it adds no production match option.

Confirmed FD callback-buffer corruption
--------------------------------------
Explicit exec callbacks can overwrite the Jacobian while FD columns are being
accumulated. This broke even a linear mixed-callback problem for all three
methods (MAXCALL30). Accumulate into the existing backup buffers only for such
callbacks, then restore; ordinary FD avoids the extra matrix copies.
The same constraints now solve in4/7/6calls (Jacobian/LMDIF/SLSQP);118tests pass.
The MMA1 unit now requests1e-8 rather than1e-4 variable precision for its
near-exact reference. Its feasibility and objective bound include the declared
constraint tolerance. The old mixed analytic/FD path had accidentally exceeded
the requested precision; no physical example was retuned.

Automatic derivative selection for mixed groups
-----------------------------------------------
One exec callback no longer suppresses FD needed by another expression-only
constraint group. Infer availability per nonempty group; supplied global
Jacobians remain preferred. Explicit grad=false requires complete callbacks.
Previously infeasible LMDIF/SLSQP controls now solve at(2,-1) in16/6calls.
All119 match tests pass. A separate Jacobian FD/PCA stale-column issue remains
under investigation; do not conflate it with this dispatch correction.

Confirmed PCA rank-loss bug (including exact supplied Jacobians)
--------------------------------------------------------------
Weak projection does not imply redundancy. LMDIF could freeze the only column
carrying a constraint, or freeze both columns jointly carrying it.
Retain the thin SVD row-space basis and check that remaining free columns span
it before rejecting a variable. Use existing rcond and machine roundoff only.
Linear exact-J controls: false ROUNDOFF after7calls -> FMIN after3calls.
All120 match tests pass, including rcond0/1e-12, previous weak-variable and
bound controls. Original CLIC and FCC-ee solenoid results/calls unchanged.

Inequality mask invalidates skipped FD columns
---------------------------------------------
An inactive inequality has a zero derivative row. When it becomes active,
previous PCA skips can hide its new columns. Invalidate on the mask change
already used to reject Broyden updates. No new threshold or stable-mask calls.
Mixed-group regression now passes with Jacobian too:7/13/6calls for
Jacobian/LMDIF/SLSQP. All120 match tests pass.

Confirm a non-root stop with a complete Jacobian
------------------------------------------------
Residuals x-1 and x*y-1 from(0,0) exposed a false stationarity: y initially
has no effect, but becomes essential at x=1. Cached FD columns or Broyden
updates could retain its zero derivative until after XTOL/ROUNDOFF stopped.
Require a complete Jacobian before accepting a non-root step/cost/roundoff
stop based on such a model. No new thresholds or user options; reached targets
and hard budgets are unchanged. Exact supplied Jacobians need no extra call.
Without/with Broyden: Jacobian8/7calls, LMDIF16/12calls, all FMIN. Previously
Jacobian/LMDIF without Broyden stopped at F~.707 after5/10calls. Budget6 is
respected in all four variants. All121match tests pass.

NLopt FD respects the command budget
-----------------------------------
A native NLopt gradient request could finish all FD probes after maxcall was
already reached: budgets1/2 used3commands, budget4 used6(two variables).
Check the budget before each probe; the existing wrapper stops NLopt.
SLSQP/LBFGS budgets1through4 now stop at exactly the requested count.
All122match tests pass. The60convex-box references also passed240/240
solver/derivative variants, including dependent columns.
The two executable help examples reproduce their documented10/4calls.

Final closure of this matching pass
----------------------------------
All122match tests and18532general tests pass(3Massertions).27of29original
physical scripts complete after corrections; all27retain exact calls,status
and best penalty. matching-final-results.json includes each reference/retry.
The two600s-incomplete cases remain explicitly open,not counted as passes.
Source review continues; see release-review-1.2.json for actual coverage.
The installed gnuplot lacks Qt; script-generation checks do not validate
Qt windows. Final numerical tests pass,closing Qt diagnostics remain logged.
Private source/binary manifests and the six-page French PDF are in:
/Users/ldeniau/Documents/Codex/2026-10-20/j/work/release-review-1.2-2026-11-21

Provided Jacobian without command
---------------------------------
command is optional: callbacks may read the variables directly. A nil cres
was nevertheless rejected even when no command was supplied. Residual matching
returned FAILURE; LBFGS could report SUCCESS at the unoptimized initial point.
Require cres only with an actual command. Jacobian/LBFGS controls now reach
FMIN in2/3calls.131help+match tests pass(123match tests),including LMDIF.

Non-finite custom scalar costs
-----------------------------
NaN from objective.exec was rejected by eval_fun, but not converted to the
ordinary invalid-domain path in opt_fun. With maxcall2, Jacobian retried18calls
and LMDIF16. Reject NaN/Inf costs before residual evaluation; the existing
budget and rollback handling now applies. Both methods return MAXCALL at2,
keep the valid initial point and cost.132help+match tests pass(124match).

Source audit after matching closure (21 November)
------------------------------------------------
All matching fixes are local commits; no push. The precise next-work inventory
is release-review-1.2.json. Further confirmed fixes: mixed knob buffer capacity
(f48e04b9), in-place map division (d955054c), 64-bit descriptor workload count
(dc48d3ac), RF chromatic tune unwrap (f1c0e504), inverse radiation coefficient
convergence (99785d2f), zero-cut octagonal aperture (67c44ebd).

The last radiation fix checks coefficients with existing TPSA eq, no difference
allocation. Only backward damping needs this inverse. On the final benchmark
batch (50m radiating ring,3processes each,30Twiss/process), medians forward
28.40->29.25ms,backward24.00->28.72ms. Do not claim a speed gain or hide the
backward cost. Raw batches, hashes and logs are in the workspace below;
tests/benchmarks/radiation-back-cost.mad reproduces the physical workload.

matching-iteration-observations.json records interrupted FCC logs, including
bstra=2. Jacobian satisfies2moreconstraints; LMDIF reaches a smaller cost,
but neither finishes. Globalization is not a global-minimum guarantee.

Private binary/source snapshot: work/release-review-1.2-2026-11-21/audit
All220tracked source files and249tracked unit-test input files match the
final private copies; final-source-manifest.json records the hashes.
PDF generator/report: work/release-review-1.2-2026-11-21/make-report.py and
output/pdf/madng-1.2-revue-matching.pdf (ten pages,rendered/visuallychecked).
The report is a scoped audit: it does not claim all src has been reviewed.

Final closure of this validation pass
-------------------------------------
18541/18541generaltests,3Massertions,346.655CPU seconds pass on private audit binary, including new survey and beam tests. All220source files and249trackedunitinputs match the validation copies. Frozen29matching scripts:27complete,all27samecalls/status/best penalty;FCC3rdchroma andLHCmulti-IP timeout600s. All data and manifests are retained. Newsourcefixes1e43d9d6(surveybackwardturns) andbe257af0(singlefunctionalparticleevaluation), documentation453fdd17. Independent photon quantiles validation782426db.
The PDF now has ten pages (layout checked after final rendering). Release-review JSON records the expanded full reads of sequence,geometry,track,beam,beta0,correct and helps. General gphys/nativeelement/TPSA/core audit and external-currentPyMADNG integration remain open; do not claim allsrc validated. No push.

User correction to physical validation protocol (21 November morning)
------------------------------------------------------------------
No10minute cutoff: follow convergence summaries; default budget100 rather than250/1000. Those existing settings are match.maxcall, so the active private reprises use maxcall100 (physics evaluations including bisections), not an invented outer-iteration option. No wall-clock timeout. LHCmulti-IP followed byFCC3rdchroma, serial, unchanged targets/bounds/physics, final private executable. Launcher and incremental logs/results: work/release-review-1.2-2026-11-21/convergence-100.py,convergence100-*.log,convergence100.json. The historical600s incompleteness must not be reported as optimizer failure. Update report/results after natural stopping.

Completed convergence-led reprises
---------------------------------
LHCmulti-IP: LHCB131calls/1147.021947CPU s,F15.429255444748;LHCB259calls/2197.982058CPU s,F13.987605743635. BothFMIN,all16constraints satisfied,matching source-comment references. FCC3rdchroma:42calls/857.946998CPU s,F8.7722350729277e-6,FMIN,all6constraints satisfied. Bothscripts exit0 andcomplete;no physics/solver change. Thusall29scripts nowcomplete,with27exact paired before/after references. The old600s cutoffs were premature,not failures. Rawconvergence100.json/logs andmatching-convergence.py preserve complete traces. Updated10page PDF plus2page madng-convergence-100.pdf show the costs and constraint counts for allthree solves. No nativejob left running; no push.

Sign and basin follow-up
------------------------
See matching-sign-basin-results.json and README.match-sign-basin.txt. Native B2
FD directions and equivalent input-sign convention checks pass. FCC local
perturbations reconverge in 4 calls each; access to its local basin uses a
nonmonotone full step after failed bisection. This is useful here but does not
provide a global convergence guarantee. No production changes or push.
