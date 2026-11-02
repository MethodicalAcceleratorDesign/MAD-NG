# Equation → observable → reference → executable coverage

Paper: Franchi, Liuzzo, Martí, arXiv:1711.06589v4, 4 April 2023.
`Implemented` refers to the cases and assumptions listed here. `Partial` identifies
an executable subset; it does not mean the entire derivation has been ported.

| Paper | Observable | Reference / native route | Status and block |
|---|---|---|---|
| II, (1)–(5) | ORM and inverse linear-error problem | Independent 4D affine solve; normal-form orbit knobs; TPSA/FD `match` | Implemented synthetic normal/skew reconstruction: `orbit`, `correction`. Full LOCO calibration/noise/identifiability studies remain. |
| (6)–(8), (15)–(16) | Strength, skew, phase and ordering conventions | Integrated fields, corrector impulse sign, wrapped phases on both sides of a corrector | Phase/order conventions exercised; systematic tilt/field equivalence remains. |
| (9), (C61) | Focusing RDT normalization | Beta-beating identity versus the two printed normalizations | Normalization audit implemented; general focusing RDT extraction remains. |
| (10) | Geometric coupling RDTs | First-order lattice sum versus native normalizing maps | Implemented for one skew source, both signs and all BPMs: `coupling`. |
| (11)–(13), (A1)–(A4) | Closed orbit, four ORM blocks | Full 4D resolvent versus native closed forms and finite corrector probes | Implemented: `orbit`. The literal truncated B-matrix construction is not yet ported. |
| (14), (17)–(18) | Diagonal ORM Jacobian | Literal Eq. (14), resolvent identity and mixed TPSA coefficients | Implemented: `response`. |
| (19)–(23) | Thick and skew ORM response | Green-product form of the first-order skew response; joint hard-edge integrals | Implemented thin skew identity and a thick-skew case: `response`, `thick`. Complete closed-form integral catalogue remains. |
| (24)–(26) | Linear dispersion, coupling and errors | Thin-bend sums, first-order skew feed-down, full coupled resolvent | Implemented thin models and quadratic remainder check: `chromatic`. Thick bending corrections remain. |
| V, (28)–(30) | Phase response to focusing errors | Scalar first-order phase kernel versus TPSA knob derivatives | Implemented: `response`. Higher-order phase corrections remain. |
| VI A, (31)–(32) | Linear chromaticity | Effective normal/skew sextupole feed-down sums versus NF and FD | Implemented thin normal/skew cases: `chromatic`. Thick sextupole averages remain. |
| VI B, (33)–(36) | Chromatic beta beating | Eq. (35), including its constant -1, versus native TPSA optics | Implemented: `chromatic`. Full Appendix-C chromatic integrals remain. |
| VI C, (37)–(39) | Chromatic phase | Eq. (37) versus normal-map phase derivatives, with origin subtraction | Implemented: `chromatic`. |
| VI D, (40)–(45) | Second-order dispersion | Physical-delta derivatives, normal/skew sextupoles and both dispersions | Implemented for zero geometric coupling: `chromatic`. General coupled B-matrix form remains. |
| VI E, (46)–(48), (B77) | Chromatic coupling RDTs | Native TPSA derivatives versus off-momentum FD at nonzero geometric coupling | Partial: `coupling`. The analytic F10011/F10101 terms and a zero-coupling-limit study remain. |
| VI F, B8 | Products of Hamiltonian terms | Perturbation-order and cross-term decomposition | Not implemented. Required before attributing higher-order discrepancies to MAD-NG. |
| VII, (49)–(53) | Sextupole identification/correction | Analytic chromaticity and D2 targets versus native parametric `match` | Implemented two-strength synthetic example: `sextupoles`. Off-momentum ORM fitting and distributed error models remain. |
| C1–C3, C13, C59 | Beta averages, thick tune response | Closed-form hard-edge integrals, independent quadrature, TPSA derivatives | Implemented: `thick`; optional `machines` reports real-lattice discrepancies. |
| C4–C8 | Thick bends, combined functions, finite steerers, full chromatic integrals | Joint scalar transport integrals and independent numerical integration | Not fully implemented; no thin-centre result is advertised as their substitute. |
| C10, (C62)–(C72) | Thick focusing/coupling RDTs | Joint integral versus separated averages | Factorization audit and joint skew-ORM test implemented: `paper-audit`, `thick`. Full RDT implementation remains. |
| C11, (C73)–(C89) | RDT extraction from one-turn matrices | Unperturbed/perturbed matrices and tracking harmonic analysis | Not implemented. This is a distinct route from the native coupling routine. |
| Figures 1–18 | Reproduction on ESRF/EBS/FCC-ee | Exact source lattices, error models and original conventions | Not reproduced. Exact ESRF/EBS inputs are not bundled. `machines` uses available LHC/FCC-ee datasets for a different, explicitly named check. |

## Next extensions

1. Establish the coupling/focusing conventions with an independent turn-by-turn
   harmonic extraction, including the one-turn-matrix formulas of Appendix C11.
2. Implement and audit the complete analytic chromatic-coupling terms of (B77),
   then the Hamiltonian products of B8. Keep truncation order explicit.
3. Complete joint thick-element integrals for bends, combined functions and finite
   correctors, using the already separate scalar transport reference.
4. Add distributed errors, rank-deficient fits, BPM calibrations, energy offsets,
   noise and sensitivity/conditioning checks for both correction approaches.
5. Reproduce the ESRF/EBS figures when the exact input versions and error models
   are available. Preserve the paper's thin/thick and edge-focusing configurations.

## Numerical evidence

`report.py` exports raw data and plots the implemented reference-lattice ORM,
field responses, chromatic functions, geometric coupling, perturbation orders,
thick corrections and correction fits. Its optional LHC B1 case compares joint
thick-source integrals with mixed parametric derivatives at all 609 BPMs.
These figures document the implemented rows above; they do not extend coverage
to equations marked pending. See `guide-notes.md` for the chapter outline.
