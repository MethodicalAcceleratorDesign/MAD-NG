# Equation -> observable -> reference -> executable coverage

Paper: Franchi, Liuzzo, Marti, arXiv:1711.06589v4, 4 April 2023.
Implemented means the stated model and order. Algebraic checks are explicitly
separated from physical tracking/optics comparisons. Printed formulas with errors
are audited rather than used as truth; details are in `findings.md`.

| Paper | Executable coverage | Limits |
|---|---|---|
| II, (1)-(5), VII, (49)-(53) | `orbit`, `correction`, `sextupoles`: independent affine orbit targets; normal/skew quadrupole and sextupole reconstruction using native parametric match. | `distributed-fit` reconstructs six normal and six skew errors, including noise and native SVD conditioning. `calibration` checks the global gain gauge and an anchored thirteen-gain fit. `joint-calibration` reconstructs twelve magnetic errors, twelve BPM gains, six BPM rolls, two corrector gains and four corrector rolls from 48 ORM values, with plane-gain anchors, heterogeneous weights and noise projection. `offenergy-fit` covers the explicit 49-53 applications. |
| (6)-(8), (15)-(16) | `conventions`, `linear`, `response`: explicit tilt/field equivalence in full third-order maps, phase wrapping on both sides of sources, more than one-turn phases. | Scalar tilt equivalence uses thin fields. |
| (9), (C61), (B44)-(B45) | `normalform`, `harmonics`, `paper-audit`: focusing lattice sum, exact beta identity, one-turn-matrix RDTs, independent turn-by-turn harmonic extraction. | The lattice sum is first order; signed-error halving checks its second-order remainder. |
| (10), (A8), (A13) | `coupling`, `normalform`, `harmonics`: geometric coupling lattice sums, normalizer ratios, tracking harmonics, both skew signs. | First-order RDT convention is explicit; finite-strength remainder retained. |
| (11)-(13), (A1)-(A4), (A13)-(A47) | `orbit`, `normalform`: exact 4D resolvent and native maps, literal truncated complex B-matrix ORM in all four blocks. | The B-matrix route is checked at its perturbation order. |
| (14), (17)-(23), (28)-(30) | `response`, `thick`, `thick-hardware`: normal/skew ORM and beta/phase derivatives, thick source and finite correctors. | `paper-integrals` explicitly checks the main printed focusing/defocusing/drift and orthogonal-dispersion expansions against the joint integral definitions. |
| (24)-(26), (B14)-(B21) | `chromatic`: thin dipole sums, full coupled resolvent and first-order skew feed-down remainder. Native bends are exact: these sums hold to their order in the angle (`common.laws`), `native-bend` gives the neglected kinematic term and its predictions. `bends`, `integrals`: sector and combined-function dispersive transport. | Hard-edge bodies; no dipole fringe or edge-angle model is inferred from these formulas. |
| (31)-(39), (B31)-(B55) | `chromatic`, `thick-hardware`: tunes, chromatic beta/phase, normal/skew sextupole feed-down and both dispersions; native TPSA and FD controls. | Eq. (38) denominator is audited. Methods 2 and 4 are compared with the distributed integral (sextupoles use at least method 4). |
| (40)-(45), (B89)-(B101) | `chromatic`, `coupled-dispersion`: physical-delta second derivative, both sextupole components, exact coupled resolvent and truncated B-matrix form. | Exact hard-edge thin-source reference; B-matrix remainder checked by halving. |
| (46)-(48), (B56)-(B77) | `chromatic-coupling`: full direct plus F terms, exact zero-geometric limit, skew/sextupole cases, normalizer coefficients, public optfun and off-energy controls. | Canonical-to-slope beta conversion is explicit. Fixed-sextupole remainder is second order in geometric skew; pure-quadratic remainder is cubic. |
| (A9)-(A12), (B1)-(B13), (B89)-(B96) | `hamiltonian`: normal/skew fields through octupoles, dispersion shifts, rigidity expansion through delta squared, independent coefficient formulas versus Cartesian complex TPSA polynomials. | Algebraic coefficient validation; no high-order particle-tracking claim follows from a coefficient count. |
| (B78)-(B88) | `hamiltonian`: ordered, detuning and phase-dependent chromatic Poisson-bracket terms, rotation denominators and their derivatives, operator sum. | Algebraic operator route validated against native Poisson brackets. The literal B85/B87 selection/phase problems have counterexamples in `paper-audit-b8`. `second-order` checks native mixed quadratic-error `gnfu`/`haml`, fixes first-order conventions and tests the two bracket signs. `chromatic-brackets` also checks nonlinear degree pairs 3+1 and 1+3 and the tune-denominator derivative through public canonical-map APIs. `chromatic-basis` gives an independent thin-lattice B77-to-generator prediction with the frame bracket (`gnf` is taken at the closed orbit: no orbit bracket; `chromatic-brackets` adds it back to the 3+1 and 1+3 predictions); all lower-order inputs are separately checked. `lhc-chromatic-basis` checks the API bridge and the B77/full-generator prediction on the native LHC: paper sources plus the native bend body, bend edges and kinetic coupling of the closed orbit, derived in `lhc-native-reference`. |
| (C1)-(C23), (C28)-(C35), (C42)-(C57) | `integrals`, `thick-hardware`: joint hard-edge averages from exponential/polynomial primitives, independent Gauss quadrature, tune/phase/beta/D2/coupling responses for thick sextupoles. | Stable zero-gradient limit. The C56 sign is audited; integral definitions take precedence. |
| (C24)-(C27), (C31), (C36) | `bends`, `integrals`, `paper-audit-extra`: sector body and forced dispersion, combined-function linear transport, signed-gradient and length scans, integration-order remainder. | C26 fails its defining integral. Combined-function native integration error is not relabeled a fringe bug. |
| (C37)-(C41), (C47)-(C50) | `thick-hardware`: finite steerer impulse and mixed quadrupole response via joint Green products, both planes. | Exact drift-source averaging; `finite-integrals` checks the C40/C41 double integral and the second-order small-phase remainder of C50. `overlapping-sources` covers coincident and partially overlapping corrector/quadrupole supports, normal and skew derivatives, exact (roundoff) for methods 2/4 and nslice 1, 2, 4 since the exact map of 967962d2. |
| (C58)-(C60) | `thick`, optional `machines`: exact beta integral and native parametric tune derivative on synthetic and real LHC/FCC lattices. | Real-lattice residuals retained; no matching of the paper's ESRF percentages. |
| (C62)-(C72) | `integrals`, `thick`, `paper-audit`: joint complex focusing/coupling integrals and skew ORM derivatives. | C71 factorization audited; `distributed-generators` checks distributed normal/skew quadratic and cubic generators, including sextupole fields inside quadrupoles, both integration orders and Richardson limits. |
| (C73)-(C93) | `normalform`, `harmonics`, `paper-audit-extra`: real/complex CS transformations, one-turn reconstruction, focusing extraction and turn-by-turn comparison. | Printed C84/C86/C90/C93 errors audited. `paper-audit-otm` exhibits the first-order bias from C87 spatial-mean subtraction, even in a single-error example. |
| (A48)-(A52) | `orm-probes`: independent on-axis coupled ORM and native finite corrector probes through sextupoles. | One-sided bias has order 1; symmetric probes have order 2. |
| Figures 1-18 | Reference-lattice data/figures plus a separate 609-BPM LHC B1 thick-source comparison. | Exact ESRF/EBS lattices and original error configurations are unavailable. The LHC is a different named application. |

## Complete numbered inventory and precise scope

`equations.json` assigns all 299 numbered equations: text 1-53, A1-A52,
B1-B101 and C1-C93. The verifier requires every ID exactly once and rejects
references to nonexistent blocks. Definitions and intermediate derivation lines
can be covered through their equivalent operator or final observable; this is
explicitly recorded rather than counted as a literal independent transcription.

All equation families now have executable coverage in the stated model and
perturbation order. Printed discrepancies are retained as audits. The off-energy
and instrument-reconstruction applications include native inverse closure;
those targets are not misrepresented as independent physical predictions.

The accepted reference substitutions remain explicit: the original ESRF/EBS
lattice and measured error files are unavailable, so the original figure data
cannot be reproduced exactly. Synthetic reference lattices and the frozen LHC
application supply the executable examples instead.

The full LHC curvilinear/fringe model exceeds the magnetic error Hamiltonian
used in B77. `curvature-domain` independently compares the native sector body
with the full canonical Hamiltonian through map degree 4, and demonstrates a
curvature/momentum feed-down term omitted by that magnetic-only model. On the
LHC, that term, the bend hard edges and the kinetic coupling of the closed orbit
account for the B77 deviation from the paper (`lhc-native-reference`); this is
an extension beyond the paper, not an unfilled equation in this inventory.

`generators` also checks native `gnfu`/`haml` against thin-source chromatic and
geometric sums with native Twiss inputs; no reference optics solver is involved
in that block.

`ex-franchi-2023.mad all both` executes every listed synthetic block. `machines` is optional.
The report exports numeric data with 17-digit precision and vector figures.

## Structural checks beyond the paper

`canonical-tracking` verifies native 6D Poisson brackets through degree 3 and
forward/backward identity through degree 4 from order-4 maps. Methods 2/4,
Lua/C++, a TPSA knob, thick quadrupoles/sextupoles and combined-function dipole
bodies/faces/fringes are covered. It does not certify every field model.
The frozen LHC inputs and their raw/archive hashes are distributed with the benchmark.
