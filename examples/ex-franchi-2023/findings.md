# Findings from the Franchi benchmark

## Corrected MAD-NG bugs

All three corrections are in `src/madl_gphys.mad`. Regression cases are in
`tests/utests/gphys.mad`; all source changes are committed, without a push.

| Commit | Trigger and previous behavior | Correction and independent check |
|---|---|---|
| `2c13cfd2` | The constant coupling is zero but a knob or momentum creates coupling. The scalar threshold erased every TPSA coefficient. The old R formulas also divided by spatial mode projections that can vanish. | Compute `R=-A21*A11^-1` without those divisions; preserve TPSA functions at zero coupling. Canonical shears give exact knob and energy derivatives. The sextupole/dispersive ring gives `d f1001/d delta = -0.1768353553 + 1.3018526784 i` at its first BPM, matching the mixed normalizer coefficients and off-energy tracking optics. |
| `17c3c97d` | RDTs used geometric-slope betas with a canonical coupling matrix. Even a fixed canonical normalizer acquired a spurious energy derivative. | Use canonical betas for the RDT normalization. An exactly fixed normalizer is invariant under momentum offsets. The full B77 geometric-source remainder now falls cubically under skew-strength halving. |
| `6ae92be9` | Both spatial cross projections vanish but cross momentum projections are nonzero. Scalar `map2bet` returned zero coupling while `optfun` recovered nonzero coupling. | Include the momentum projection ratios in scalar coupling detection. A canonical skew shear with strength 0.2 has `r21=-0.2`, `f1001=f1010=-0.05`; scalar and functional routes agree. |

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

The B78 operator identity and its chromatic coefficient sums are implemented and
cross-checked against native complex TPSA Poisson brackets. This is an algebraic
validation, not yet a complete second-order physical normal-form reconstruction.
Do not add these terms to B77 blindly: for a purely quadratic skew perturbation,
B77 already agrees with the native derivative up to a cubic remainder. A common
coordinate/truncation convention must be established before combining the two.

The hard-edge thick-integral implementation keeps products joint. It covers
quadrupole focusing and defocusing, drift correctors/sextupoles, forced dispersion,
and combined-function transport. Literal printed expansions are distinguished
from their corrected integral definitions. Exact ESRF/EBS figure reproduction,
full LOCO calibration/noise studies and arbitrary distributed nonlinear error
models remain separate work; see `coverage.md`.
