# Findings from the Franchi benchmark

## Corrected MAD-NG bugs

All four corrections are in `src/madl_gphys.mad`. Regression cases are in
`tests/utests/gphys.mad`; all source changes are committed, without a push.

| Commit | Trigger and previous behavior | Correction and independent check |
|---|---|---|
| `2c13cfd2` | The constant coupling is zero but a knob or momentum creates coupling. The scalar threshold erased every TPSA coefficient. The old R formulas also divided by spatial mode projections that can vanish. | Compute `R=-A21*A11^-1` without those divisions; preserve TPSA functions at zero coupling. Canonical shears give exact knob and energy derivatives. The sextupole/dispersive ring gives `d f1001/d delta = -0.1768353553 + 1.3018526784 i` at its first BPM, matching the mixed normalizer coefficients and off-energy tracking optics. |
| `17c3c97d` | RDTs used geometric-slope betas with a canonical coupling matrix. Even a fixed canonical normalizer acquired a spurious energy derivative. | Use canonical betas for the RDT normalization. An exactly fixed normalizer is invariant under momentum offsets. The full B77 geometric-source remainder now falls cubically under skew-strength halving. |
| `6ae92be9` | Both spatial cross projections vanish but cross momentum projections are nonzero. Scalar `map2bet` returned zero coupling while `optfun` recovered nonzero coupling. | Include the momentum projection ratios in scalar coupling detection. A canonical skew shear with strength 0.2 has `r21=-0.2`, `f1001=f1010=-0.05`; scalar and functional routes agree. |
| `1efacd8f` | A coasting normalizer depends on `pt`. `analyse().gnfu` combined real longitudinal axes with complex transverse axes and integrated using the total variable degree. | Integrate the transverse field only and divide by its transverse degree. For the known normalizer `A=exp(:0.02*x*y*pt:)`, each of the four corresponding coefficients is `-0.005`; previously it was `-0.0033333333 - 0.0008333333 i`. Powers `pt`, `pt^2`, `pt^3`, knob orders 0-2 and a genuine 6D control are covered by regressions. Native lattice `gnfu` and `haml` also match the paper sums. |

Eigenmode spatial phases are undefined at a zero spatial projection. Their zero
placeholder is retained; the regular coupling matrix and RDT derivatives are
computed independently of those phases.

## Printed formulas that fail their defining identities

These are paper discrepancies, not MAD-NG failures. `paper-audit` and
`paper-audit-extra` contain small numerical counterexamples and controls.

| Formula | Check and required interpretation |
|---|---|
| (9) versus (C61) | The focusing RDT normalization differs by a factor eight. The beta-beating identity selects (C61). |
| (38) | The vertical phase response prints `sin(2*pi*Qx)` in its denominator. The vertical tune is required. The scalar phase derivative and native momentum derivative agree using `Qy`. |
| (C26) | At fixed sector curvature, it is not the integral of (C25). Integrate `cos(h*s)` and `sin(h*s)` with their changing argument; the general C29-type transport integral supplies the result. |
| (C56), sine integral | The cubic `alpha*Dprime*L^3/(2*beta)` term has the opposite sign from integrating (C54)/(C55). |
| (C71) | Separate means do not equal the mean of the joint product in (C63). Keep the covariance. |
| (C84) | The lower off-diagonal phase must be conjugated. Otherwise the determinant is not one and the generated real-coordinate map need not be real. |
| (C86) | The RDT phase enters through `sin(q)`, not `sinh(q)`. Direct matrix multiplication in (C83) supplies the control. |
| (B78) | In the first-order convention fixed by A10 and the native lattice sums, the two correction brackets require minus signs. `second-order` compares native `gnfu`/`haml` with both alternatives for both source orders, coincident sources and both skew signs. The public `exppb` control also covers an energy-linear skew Hamiltonian. This is not yet a general nonlinear chromatic reconstruction. |
| (B85) | The literal grouped detuning sum loses the plane-selection dependence. A `1001` target contracts the two detuning coefficients with their difference, not a common sum times `1-1`. |
| (B87) | The source phases are interchanged relative to their Hamiltonian coefficients. A two-source monomial counterexample disagrees with the Poisson-bracket operator; B78 supplies the corrected route. |
| (C87) | Spatial-mean subtraction is a heuristic, not an extraction identity. On the single-error FODO example it introduces a first-order bias, while direct eigentune-based extraction has a second-order remainder. |
| (C90)/(C93) | The off-diagonal CS similarity-transform entries are inconsistent with (C75)/(C83). The upper-right term is `deltaM12/beta`; the lower-left is `alpha*deltaM11-alpha^2*deltaM12/beta+beta*deltaM21-alpha*deltaM22`. |

For (C88)/(C91), the implementation keeps the magnitude nonnegative and carries
the sign of `sin(mu)` in the phase. This matters for tunes above a half integer.
The paper's signed inverse-sinh expression can reproduce the complex number but
must not be interpreted literally as a nonnegative magnitude in that branch.

## Conventions and remaining limits

B77 requires consistent rigidity and beta conventions. The native beta is
canonical; its normalized energy derivative needs `+1` to become the
geometric-slope beta derivative before combining it with the explicit rigidity
term. The benchmark checks this conversion through an independent derivative of
the geometric lattice sum and through native TPSA and finite-energy probes.

The printed B78 brackets and their chromatic coefficient sums are cross-checked
against native complex TPSA Poisson brackets as algebra. The separate physical
`second-order` test fixes the first-order conventions and finds minus signs for
the two correction brackets. It uses only native tracking and normal-form APIs
for the compared result. The `chromatic-brackets` block extends the native control to nonlinear degree
pairs 3+1 and 1+3, and to tune-denominator derivatives. It also checks the
reduced map directly. A complete realistic-lattice prediction in the B77
reference basis remains separate from these canonical Hamiltonian controls.
Do not add these terms to B77 blindly: for a purely quadratic skew perturbation,
B77 already agrees with the native derivative up to a cubic remainder. A common
coordinate/truncation convention must be established before combining the two.

The hard-edge thick-integral implementation keeps products joint. It covers
quadrupole focusing and defocusing, drift correctors/sextupoles, forced dispersion,
and combined-function transport. Literal printed expansions are distinguished
from their corrected integral definitions. Exact ESRF/EBS figure reproduction,
joint magnetic-error/gain/roll LOCO fits and arbitrary distributed nonlinear error
models remain separate work; see `coverage.md`.
