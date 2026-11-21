Direction/sign and local-basin diagnostics (2026-11-21)
====================================================
These controls use native MAD-NG tracking and normal forms. They do not replace
physics with a surrogate, modify src, or rerun the complete LHC matching.
The private executable is the final validated binary from the release review.

B2 derivative check
-------------------
Prepare a private copy of ex-lhc-f2002.mad selecting only b2 in its beam loop.
Keep all physical settings and targets. From that example's private directory:
  "$private_mad" "$bench/match-lhc-jacobian.mad" "$B2_SCRIPT"
The initial weighted residual Jacobian is compared with centered native probes:
quadrupoles, h=1e-6 and h/2 with Richardson; octupoles, h=0.1. Each direction
uses sin(i) in its family block. This tests two directional combinations across
all 16 residuals, not each of 32 columns independently. Seven command evaluations,
plus the original example's reference evaluation. Worst normalized row errors:
quadrupoles 1.2548529033848e-8, octupoles 1.7161827514656e-11. PASS.

B2 equivalent input convention
------------------------------
  DIRECTION_REENCODER="$bench/direction-reencode.mad" \
    "$private_mad" "$bench/match-lhc-direction.mad" "$B2_SCRIPT"
For the actual LHC element set, change seq.dir from -1 to +1, invert the corresponding
raw field strengths, bend/edge angles and direction-sensitive patch angles.
Keep the element order, lengths, tilt, misalignment and physical products fixed.
This is an input-convention covariance test, NOT a reversal of the lattice order
and NOT a claim that B1/B2 are the same physical problem. The helper is a scoped
benchmark, not a general re-encoding API for arbitrary user elements.
The two IP one-turn maps (all 6 outputs, order 4 and 32 knobs), 16 weighted residuals
and their Jacobian have zero difference norms. PASS. It checks direction signs
in the tested implementation; it cannot certify the lattice against external
physical/magnetic data. The small calibration also passes Lua/C++ with skew
fields, curved/straight fringes, solenoid, patches, RF and two knobs.

FCC local basin
---------------
Create FCC_ROOT as a Lua file returning the 8 final strengths, in k2s1..k2s8 order,
from the native completed FCC summary. From its private example directory:
  FCC_ROOT="$root_file" FCC_SEED_SIGN=1 \
    "$private_mad" "$bench/match-fcc-local-basin.mad" match_3rdchroma.mad
  FCC_ROOT="$root_file" FCC_SEED_SIGN=-1 \
    "$private_mad" "$bench/match-fcc-local-basin.mad" match_3rdchroma.mad
Initial strengths are root_i  +/- 1e-3*sin(i)*max(1,abs(root_i)). Both starts reach
FMIN/all 6 constraints in 4 calls, costs 3.3159090349025e-7 and 2.2350582326832e-7.
This demonstrates a finite LOCAL basin, not robustness from arbitrary starts.

Interpretation of the full native trajectories
---------------------------------------------
Calls = initial evaluation + principal trials + bisection probes:
B1: 31 = 1 + 12 + 18; B2: 59 = 1 + 23 + 35; FCC: 42 = 1 + 11 + 30.
Repeated SVD reductions within a bounded step do not count as new physics calls.
B1/B2 first full-J rank 16; smallest/largest singular value 9.451e-9/1.338e-8.
Thus B2 is not initially worse by this particular condition measure.

FCC: call 30 cost 1.16966e6;call 32 full trial 2.52169e6, 4 violated constraints.
Calls 33..37 cost 4.74862e6,5.71211e6,4.80180e6,3.85267e6,3.23706e6.
The bisection finds nothing better than the full trial 32 and restores it,
although it costs more than the previous iterate 30. Subsequent full trials 38..42
cost706300,299968,5521.79,3.03337,8.77224e-6 and reach the target. Existing
secant/geodesic defaults remain in place; the log does not identify whether each
geodesic correction was used, so do not call these necessarily pure Newton steps.
The local finish is regular; access to the basin is a useful but unguaranteed
nonmonotone continuation. The code does not impose an Armijo/global convergence
condition when all line probes fail. No bug is declared from this observation,
and no optimizer change is made. Forbidding every cost increase would remove the
successful route observed here. Any new globalization requires theory and broad
validation, retaining success priority and minimal physical calls.

Raw evidence and private launchers are in:
work/release-review-1.2-2026-11-21/{b2-sign-check.log,b2-covariance.log,
fcc-near-plus.log,fcc-near-minus.log,sign-basin-checks.json}.
The versioned matching-sign-basin-results.json records exact values and limits.
