# Material for a Practical Guide chapter

Working title: **From analytic optics to parametric correction: a reproducible
Franchi benchmark with MAD-NG**. This is material for a future chapter; it does not
modify the guide itself.

## 1. Define the physical question and the conventions

Start with the periodic six-cell reference channel. State the field strengths,
locations, energy, coordinate system and hard-edge assumptions. Explain that it
is not a surveyed machine. Show why `pt` and relative momentum `delta` derivatives
must be converted, including the second-order chain rule. State the integrated
strength, factorial and coupling-RDT conventions before comparing numbers.

## 2. Compute an ORM three ways

Use the independent 4D closed-orbit solve as the analytic reference. Extract
corrector coefficients from the native normalizing damap. Apply finite corrector
probes. Plot all four blocks and their absolute residuals, not merely superposed
curves. Use `01-orbit.pdf`; its FD step is 1e-6 rad.

The two native engines are checked separately. An agreement between FD and TPSA
checks derivative consistency; the independent linear model supplies the physical
reference in this controlled regime.

## 3. Replace repeated field probes by mixed TPSA derivatives

Explain the coefficient for `corrector x field error`, and its relation to a
column of the ORM Jacobian. Compare literal Eq. (14), the equivalent resolvent
identity, mixed TPSA derivatives and FD in the field strength. Use
`02-jacobian.pdf`. The FD comparison uses corrector knobs for the ORM itself;
it is not an all-FD four-point mixed derivative.

## 4. Go off momentum

Use horizontal and vertical dispersion plus normal/skew sextupoles to exercise all
terms of the implemented feed-down formulas. Show D, D2, normalized chromatic beta
beating (including the constant -1), and chromatic phase. Use `03-dispersion.pdf`
and `04-chromatic.pdf`. Explain the finite-step and cancellation errors in the
second-order FD, rather than calling their difference from TPSA a tracking bug.

## 5. Separate perturbative error from numerical error

Use `05-coupling.pdf` and `06-convergence.pdf`. Vary an injected error while
holding the model fixed. The observed ORM remainder has order approximately 2;
the single-skew RDT example has order approximately 3 because of odd symmetry.
This is a specific test case, not a universal third-order bound for all coupling
formulas in the paper. The analytic reference is deliberately truncated here.

Include the Eq. (9)/(C61) factor-eight inconsistency and the C63/C71 covariance
audit. A paper formula must be checked against its derivation and assumptions.
The benchmark must not force MAD-NG to match an inconsistent normalization or an
unstated factorization approximation.

## 6. Account for finite magnetic length

Compare the midpoint beta estimate with the hard-edge beta integral and a native
TPSA tune derivative. Then integrate the joint response products through a real
source quadrupole. `08-lhc.pdf` applies the calculation to LHC B1, with 609 BPMs
and only two Twiss commands. It is an application of the formulas, not a
reproduction of the ESRF figures. The source/corrector choices and complete raw
vectors are retained with the output.

State both the global RMS residual and the peak-normalized residual. Avoid
pointwise relative errors at response zeros. Keep residual physical/model effects
visible instead of retuning the inputs to improve agreement.

## 7. Reconstruct injected errors

Use `07-correction.pdf` to recover normal/skew quadrupole errors from ORM data,
and normal/skew sextupole strengths from chromatic quantities. Show each expensive
Twiss evaluation, including FD probes. Discuss unit weights as a feature of this
small, noise-free demonstration. Practical weights, degeneracies, noisy data and
large distributed error models require separate examples.

## Reproduction and scope

The report command, raw TSV data, plot scripts, individual vector figures and
manifest form the inspectable evidence. The source snapshot and suite hashes
identify what was run. Record the chosen FD steps and perturbation scan ranges.
CPU values from one pass are diagnostics, not a performance comparison under
controlled load.

The chapter should link to `coverage.md` and distinguish lattice tracking,
canonical-map controls and algebraic identities. The extended figures cover
nonlinear chromatic brackets, full B77 frame conversion at the closed orbit, noisy distributed
reconstruction, gain calibration and the frozen LHC reference. In the LHC,
show the full physical model and magnetic reference control side by side;
do not present a control-model agreement as validation of omitted curvature terms.
Joint magnetic/gain/BPM-roll reconstruction is demonstrated with explicit plane-gain anchors and SVD noise projection. Corrector rolls, heterogeneous weights, noise scaling and overlapping thick sources are now included. The numbered inventory covers all 299 equations through explicit predictions, defining identities or audits.
Exact ESRF/EBS reproduction requires the original inputs.

Use the two-command verification/rendering workflow in the README. The PDF and
raw data are linked by hashes. Present negative controls and the 6D symplectic/
reversibility checks alongside the equation residuals. The displayed 1e-16 floor
is a plot convention; raw data and tolerance fractions remain unmodified.

## Complete-paper closing examples

Use the off-energy inversion figure to connect Eqs49-53: one batched command
contains both energy offsets. Distinguish inverse closure targets from independent
physical predictions. Present the correct `bstra=0` statistical objective and
heterogeneous weights alongside the joint instrument fit.

Show integration-order convergence of distributed thick generators and
coincident/partially overlapping source responses at a fixed physical model.
Explain why nslice is varied for this convergence check only. Use the finite
corrector scan to demonstrate A48-A52 bias cancellation.

Close with the equation inventory and explicit printed-formula audits. The curved
sector Hamiltonian example separates the actual native physical model from the
magnetic-only assumptions of the paper; full-LHC B77 disagreement is not silently
removed or assigned to a production bug.
