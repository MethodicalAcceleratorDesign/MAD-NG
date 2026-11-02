# Equation -> observable -> reference -> executable coverage

Paper: Franchi, Liuzzo, Marti, arXiv:1711.06589v4, 4 April 2023.
Implemented means the stated model and order. Algebraic checks are explicitly
separated from physical tracking/optics comparisons. Printed formulas with errors
are audited rather than used as truth; details are in `findings.md`.

| Paper | Executable coverage | Limits |
|---|---|---|
| II, (1)-(5), VII, (49)-(53) | `orbit`, `correction`, `sextupoles`: independent affine orbit targets; normal/skew quadrupole and sextupole reconstruction using native parametric match. | Distributed LOCO calibration, noise and identifiability studies remain. |
| (6)-(8), (15)-(16) | `conventions`, `linear`, `response`: explicit tilt/field equivalence in full third-order maps, phase wrapping on both sides of sources, more than one-turn phases. | Scalar tilt equivalence uses thin fields. |
| (9), (C61), (B44)-(B45) | `normalform`, `harmonics`, `paper-audit`: focusing lattice sum, exact beta identity, one-turn-matrix RDTs, independent turn-by-turn harmonic extraction. | The lattice sum is first order; signed-error halving checks its second-order remainder. |
| (10), (A8), (A13) | `coupling`, `normalform`, `harmonics`: geometric coupling lattice sums, normalizer ratios, tracking harmonics, both skew signs. | First-order RDT convention is explicit; finite-strength remainder retained. |
| (11)-(13), (A1)-(A4), (A13)-(A25) | `orbit`, `normalform`: exact 4D resolvent and native maps, literal truncated complex B-matrix ORM in all four blocks. | The B-matrix route is checked at its perturbation order. |
| (14), (17)-(23), (28)-(30) | `response`, `thick`, `thick-hardware`: normal/skew ORM and beta/phase derivatives, thick source and finite correctors. | Generic closed Green-product integrals are used; not every printed trigonometric expansion is separately certified. |
| (24)-(26), (B14)-(B21) | `chromatic`: thin dipole sums, full coupled resolvent and first-order skew feed-down remainder. `bends`, `integrals`: sector and combined-function dispersive transport. | Hard-edge bodies; no dipole fringe or edge-angle model is inferred from these formulas. |
| (31)-(39), (B31)-(B55) | `chromatic`, `thick-hardware`: tunes, chromatic beta/phase, normal/skew sextupole feed-down and both dispersions; native TPSA and FD controls. | Eq. (38) denominator is audited. Method 2 is compared with its midpoint sextupole quadrature; method 4 with the distributed integral. |
| (40)-(45), (B89)-(B98) | `chromatic`, `coupled-dispersion`: physical-delta second derivative, both sextupole components, exact coupled resolvent and truncated B-matrix form. | Exact hard-edge thin-source reference; B-matrix remainder checked by halving. |
| (46)-(48), (B56)-(B77) | `chromatic-coupling`: full direct plus F terms, exact zero-geometric limit, skew/sextupole cases, normalizer coefficients, public optfun and off-energy controls. | Canonical-to-slope beta conversion is explicit. Fixed-sextupole remainder is second order in geometric skew; pure-quadratic remainder is cubic. |
| (A9)-(A12), (B1)-(B13), (B89)-(B96) | `hamiltonian`: normal/skew fields through octupoles, dispersion shifts, rigidity expansion through delta squared, independent coefficient formulas versus Cartesian complex TPSA polynomials. | Algebraic coefficient validation; no high-order particle-tracking claim follows from a coefficient count. |
| (B78)-(B88) | `hamiltonian`: ordered, detuning and phase-dependent chromatic Poisson-bracket terms, rotation denominators and their derivatives, operator sum. | Algebraic operator route validated against native Poisson brackets. Full physical second-order normal-form reconstruction and every literal B85/B87 expansion remain to be reconciled. |
| (C1)-(C23), (C28)-(C35), (C42)-(C57) | `integrals`, `thick-hardware`: joint hard-edge averages from exponential/polynomial primitives, independent Gauss quadrature, tune/phase/beta/D2/coupling responses for thick sextupoles. | Stable zero-gradient limit. The C56 sign is audited; integral definitions take precedence. |
| (C24)-(C27), (C31), (C36) | `bends`, `integrals`, `paper-audit-extra`: sector body and forced dispersion, combined-function linear transport, signed-gradient and length scans, integration-order remainder. | C26 fails its defining integral. Combined-function native integration error is not relabeled a fringe bug. |
| (C37)-(C41), (C47)-(C50) | `thick-hardware`: finite steerer impulse and mixed quadrupole response via joint Green products, both planes. | Exact drift-source averaging; every approximate PC/PS expansion and overlapping source intervals are not separately covered. |
| (C58)-(C60) | `thick`, optional `machines`: exact beta integral and native parametric tune derivative on synthetic and real LHC/FCC lattices. | Real-lattice residuals retained; no matching of the paper's ESRF percentages. |
| (C62)-(C72) | `integrals`, `thick`, `paper-audit`: joint complex focusing/coupling integrals and skew ORM derivatives. | C71 factorization audited; arbitrary multi-source thick RDT reconstruction remains. |
| (C73)-(C93) | `normalform`, `harmonics`, `paper-audit-extra`: real/complex CS transformations, one-turn reconstruction, focusing extraction and turn-by-turn comparison. | Printed C84/C86/C90/C93 errors audited. C87 spatial-mean removal is not claimed valid for arbitrary distributed errors. |
| Figures 1-18 | Reference-lattice data/figures plus a separate 609-BPM LHC B1 thick-source comparison. | Exact ESRF/EBS lattices and original error configurations are unavailable. The LHC is a different named application. |

## Remaining work before claiming the whole paper validated

1. Reconcile the fully expanded B85/B87 terms and the second-order physical
   normal-form reconstruction with the coordinate conventions of B77.
2. Extend the distributed-error and source-overlap studies, including the C87
   spatial-mean heuristic, multi-source thick RDTs and PC/PS small-phase expansion.
3. Add full calibration/conditioning/noise examples for the inverse problems.
4. Reproduce ESRF/EBS figures only with their exact lattice/error inputs.

`run.mad all both` executes every listed synthetic block. `machines` is optional.
The report exports numeric data with 17-digit precision and vector figures.
