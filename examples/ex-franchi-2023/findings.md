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
| (B88), first line | A plus sign is missing between the bar and hat terms. The second line of the same equation explicitly supplies the sum; a product would also have the wrong perturbation order. |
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
reduced map directly. The `chromatic-basis` block now supplies the common-frame thin-lattice
prediction, including the dispersive-translation bracket. Removing either
conversion term fails an intended sensitivity control. B77 already differentiates
energy-dependent optics and includes sextupole feed-down; B78 cannot simply be
added as a further physical correction.

## Frozen LHC reference and model boundary

The optional LHC case uses checksummed, distributed B1 inputs. Global maps are
expanded about the native physical closed orbit, and the initial normalization
point is explicitly saved. Methods 2 and 4 are checked with Lua and C++.
The API bridge between the linear RDT derivative and the full generator agrees
to about 2e-12; this bridge uses native lower-order inputs.

The lattice is the native one: no element is replaced. The paper B77 (magnetic
skew sources: probe, sextupoles with the vertical orbit and mixed dispersion)
differs from the native B77 by 3.42e-6 in 1001 (of 0.108) and 4.30e-8 in 1010,
for both integration orders. `lhc-native-reference` derives the terms that the
magnetic model leaves out from the exact Hamiltonians of MAD-NG, expanded to
second order about the chromatic closed orbit (the vertical orbit is of order
j, the probe strength):

- bend body `h*py(delta)/pz*x*py`, from `-(1+h*x)*pz`: 1.03e-6 in 1001;
- bend hard edges `b0*y(delta)/pz*px*y`, from the PTC fringe
  `b0*px*y^2/(2*pz*cos(e)^2)` (`b0=+k0` at the entry, `-k0` at the exit; rbends
  are sbends with `e+angle/2`): 2.41e-6;
- kinetic coupling `px(delta)*py(delta)/pz^3*px*py` in every element: 4.2e-10.
  It is of order j only through the nominal closed orbit of 3.4e-8 m, made by
  the rbends of the lattice file (`k0*l-angle` about 1e-10, predicted to 8e-7);
  with `k0=angle/l` the orbit and this term vanish.

Each term `c(delta)*X*Y` adds `c(0)` to the geometric coupling and
`c'(0)*value+c(0)*value'` to B77. The paper plus these terms gives B77 to
2.8e-11 (method 2) and 2.6e-11 (method 4), 1.3e-12 in 1010; without the orbit,
1.1e-11. The same terms predict the full generator (4e-11), the geometric
coupling (1e-13) and, with `x0*dG/ddelta` of the probe on the orbit, the mixed
dispersion (6e-17). Their cubic parts (`h*x*(px^2+py^2)/2`, the edge term and
the kinetic feed-down `px0*px*(px^2+py^2)/2`) bring the cubic generators from
4.1e-4 to 1.3e-8 relative (3.6e-9 without the orbit). These two last remainders
are measured, not derived. The kinetic integral needs the optics inside the
quadrupoles: they are integrated with 8 slices (Simpson); with one slice their
integration error on this term is 1.5e-10 (method 2, order 2 in the slices).

## Verification strength

The default 37 blocks make 19,128 comparisons across both engines; the optional
LHC case adds 144. Four fresh processes repeat the suite with JIT on/off.
Nine deliberately injected defects are rejected for the intended reason in
each engine. Exported native columns agree bit for bit between Lua and C++;
the audited LHC native values do so with JIT on and off separately.
Source, binary, input, raw-data and log hashes identify the numerical evidence.
Counts include reference consistency checks, not only independent observables.

Native order-4 tracking maps also satisfy all 15 coordinate Poisson brackets
through degree 3 and forward/backward identity through degree 4. Both integration
orders cover thin and thick magnets, a TPSA knob, combined dipole fields and
faces/fringes. The maximum weighted coefficient residual is about 3e-15.
Coordinate scales are (1e-3,1e-4,1e-3,1e-4,1e-2,1e-5), and the knob scale is
1e-3. The common canonical action scale is 1e-7. This is a coefficientwise
truncated-map test, not an unbounded phase-space error estimate. Degree-4
Poisson brackets would require order-5 maps and are not asserted here.

No further production bug was established in this extension. One benchmark
weakness was fixed: missing BPM rows could previously skip comparison loops.
The wrappers now require surviving particles, map data and complete named BPM
coverage. A negative control proves that missing data cannot silently pass.

The hard-edge thick-integral implementation keeps products joint. It covers
quadrupole focusing and defocusing, drift correctors/sextupoles, forced dispersion,
and combined-function transport. Literal printed expansions are distinguished
from their corrected integral definitions. Exact ESRF/EBS figure reproduction,
full-curvilinear extensions exceed the paper model; see `coverage.md` for the complete numbered inventory.

## Joint magnetic and instrument reconstruction

`joint-calibration` fits 48 ORM entries from four correctors and six two-plane
BPMs. The independent scalar coupled model generates targets with six normal
and six skew quadrupole errors, twelve BPM gains, six BPM rolls, two free
corrector gains and four corrector rolls. Corrector rotations act on the kick;
BPM rotations act before the coordinate gains. One corrector gain per plane is known.

The unanchored start has two plane-gain null vectors, both checked explicitly.
The anchored weighted 48-by-36 Jacobian has full rank, with condition about 451
in the chosen native parameter units. Weights vary between rows; the injected
noise standard deviation varies inversely with the weight. The independent
native SVD projection predicts parameter shifts and the weighted residual floor.

Noise-free recovery takes four native parametric Twiss calls and agrees to
about 6e-15. Each noisy fit takes five calls. For noise amplitudes 5e-7 and 1e-6,
the difference from the linear parameter prediction is about 1.16e-11 and
4.69e-11: the nonlinear remainder is quadratic in noise amplitude. The weighted
residual RMS at amplitude 1e-6 is about 2.932e-7.

This extension exposed benchmark setup errors, not a production bug. The native
supported options are `objective.tol` and `rtol`, not `ftol` and `frtol`.
Noisy least squares must use `bstra=0` when the selected solution should minimize
the quadratic cost. The default selection also counts satisfied constraints;
that is a different objective. With the explicit cost strategy, the separate
distributed magnetic fit also needs five calls for its stated noisy case.

## Distributed and overlapping thick sources

`distributed-generators` compares native normal-form generators with exact
closed source integrals for distributed normal/skew quadratic and cubic fields.
Cubic source integrals are independently checked by Gauss quadrature. The sextupole
fields occupy the same hardware as finite quadrupoles. Two lattices include both
gradient signs, distributed errors and more-than-one-turn phases. Quadratic
first derivatives agree at roundoff; cubic remainders converge with orders 2/4.
Richardson extrapolation removes the leading integration term.

`overlapping-sources` checks the finite-corrector/quadrupole double Green integral
for coincident and partially overlapping supports. The mixed normal and skew
responses use native parametric Twiss. The quadrature is split at the overlap
boundaries and at the Green-function diagonal. Since 967962d2 the quadrupole
map is exact in its dipole terms (knl/ksl): the remainder at 1/2/4 slices,
method 2, went from 1.24/0.308/0.0770 (order 2.007, as in v1.2.0) to
3.2e-13/4.0e-13/3.7e-13, so the order and Richardson checks became noise. Each
coefficient is now checked against its double integral for both methods and
nslice 1, 2, 4, at 1e-13 of the largest coefficient (measured at most 8.6e-15).

`paper-integrals` additionally transcribes the main focusing/defocusing/drift
expressions and the four orthogonal-dispersion terms of C33/C34, checking their
literal values against the integral definitions. A48-A52 are tested by actual
finite corrector probes through sextupoles: one-sided bias is first order in the
step and symmetric-probe bias is second order.

## Off-energy sextupole reconstruction

`offenergy-fit` supplies executable applications of Eqs49-53. Four independent
normal/skew sextupole errors are recovered from batched off-energy ORM/dispersion,
chromatic beta/RDT/D2, or chromatic phase/RDT/D2. Every fitted Jacobian has full
column rank. The two off-energy rays are handled by one native Twiss command.
The systems need three, two and two fit calls respectively. Symmetric differences
at two energy steps also check Eq51 with its second-order remainder.

The targets for this inverse closure are produced by the native physical model.
It checks the API, derivative extraction, batching and reconstruction; independent
physical predictions remain supplied by the other equation blocks. No claim of
independent measured-data validation follows from inverse closure.

## Native thin bend and the paraxial dipole of the paper

Since MAD-NG 1.2 the thin multipole with angle is the field kick between two exact half
rotations of the frame (a kick of the reference particle by `ksl[1]` is no longer a bend: the
vertical bend of the synthetic lattices is a tilted multipole). Its map is the flow of
`H = angle*x*(1-pz)`, `pz = sqrt((1+delta)^2-px^2-py^2)`, up to `angle^3`; the paper keeps
`pz ~ 1+delta`, i.e. `H = -angle*x*delta`. The neglected kinematic term is
`angle*x*(px^2+py^2)/(2*(1+delta))`. Measured consequences for `angle = 0.02`, six bends:

| Quantity | Deviation native - paper | Order | After the prediction | Order |
|---|---|---|---|---|
| on-momentum closed orbit | residual kick `r = -angle^3/24` per bend | 3 | 9.3e-11 | 6 |
| dispersion at the BPMs | 1.2e-5 | 3 | 4.8e-9 (x), 3.7e-10 (y) | 5, 4 |
| beta at the BPMs (relative) | 1.9e-5 (with sextupoles) | 3 | 9.9e-9 | 4 |
| chromaticity x, y (bend alone) | 8.12e-4, 4.05e-4 = 2.0303, 1.0133 `angle^2` | 2 | 4.1e-8, 2.2e-8 | 4 |
| chromaticity with sextupoles | 8.3e-4, 4.1e-4 | 2 | 3.1e-8, 2.7e-8 | 4 |
| chromatic beta | 6.5e-4 | 2 | 4.7e-8 | 4 |
| chromatic phase | 4.3e-3 | 2 | 2.0e-7 | 4 |
| same three, coupled lattice (4D model) | 8.1e-4, 6.5e-4, 4.3e-3 | 2 | 3.2e-8, 1.4e-7, 1.7e-7 | 4 |
| `f3000` (coupled lattice: projected sum) | 3.9e-4 | 1 | 1.0e-8 (7.6e-9) | 3 |
| `f3000`, complete third order (Strang term of the bend, orbit in the drifts) | 3.9e-4 | 1 | 1.9e-12 (2.0e-12) | 5 |
| second-order dispersion | 3.4e-4 | 3 | 3.0e-9 to 8.8e-8 | 5 |
| chromatic coupling `f1001`, `f1010` in `delta` | 1.8e-4 | 2 | 5.9e-9 to 1.3e-7 | 4 |
| thick lattice (`thick-hardware`): chromaticity, chromatic beta, phase | 1.0e-3, 6.6e-4, 5.4e-3 | 2 | 3.1e-9, 4.8e-9, 1.7e-8 (exact model, one native slice) | 4 |
| same: second-order dispersion, chromatic coupling | 6.6e-4, 2.9e-4 | 3, 2 | 2.0e-9, 4.0e-10 | 5, 4 |
| sextupole strength fitted on the paper formulas (normal; skew 1.8e-5, no definite order) | 1.25e-3 | 1 | 2.6e-8 (skew 3.6e-8; fit residuals 2.0e-8, order 4) | 3 |

The predictions (`kinematic-reference`) follow from the exact thin bend, rotation `a/2`, kick
`-a`, rotation `a/2`, with `p0 = sin(a/2)-a`:

- on momentum the reference particle leaves with `r = cos(a/2) p0 + sin(a/2) sqrt(1-p0^2)`
  `= -a^3/24 + ...`: a closed orbit of order 3, the Green sum of these kicks;
- the dispersive kick is `k = sin(a/2) (cos(a/2) + (1 - p0 sin(a/2))/sqrt(1-p0^2)) = a + a^3/12 + ...`
  in `px`, i.e. `k - r` in slope; the closed orbit in a quadrupole is a dispersive kick `K1 x`
  and in a sextupole a gradient error `K2 x - J2 y` (added to the reference optics) and a skew
  one `K2 y + J2 x` (kept as a dispersive kick only);
- on the dispersive orbit the kinematic term is the chromatic quadratic source
  `delta (S (px^2+py^2)/2 + K0 Dx' x px - J0 Dy' y py)`, `S = K0 Dx - J0 Dy`, `D'` averaged across
  the bend: with `B` the `x px` and `C = S` the `px^2` coefficients, the tune source is
  `T = C gamma - 2 B alfa` (chromaticity `T/4pi`) and the beating source is the complex amplitude
  `g = -(C (1-alfa^2)/beta + 2 alfa B) - 2i (B - C alfa/beta)`, which replaces `K1 beta cos`
  and `K1 beta sin` of the formulas of the paper by the real and imaginary parts of
  `g exp(2i tau)`.

Second-order dispersion (second derivatives in `delta`): the slope of the reference particle
through the bend (`-2a - 5a^3/8 + ...` instead of `-2a`), the kinematic term at the dispersive
orbit entering the bend with its second-order Lie terms (slope `-K0 (P^2+Py^2) - K0 (K0 P - J0 Py)`,
position `2 S P + K0 S`, `P = D'` before the bend), and the closed orbit in the quadrupoles
(`-2 K1 x`) and sextupoles.

Chromatic coupling: the cross part of the kinematic source, `delta (K0 Dy' x py - J0 Dx' y px)`;
where `x y` has the amplitude `sqrt(betx bety)`, `x py` has `-sqrt(betx/bety) (alfy + i sign)` and
`y px` has `-sqrt(bety/betx) (alfx + i)` (`sign = -1, +1` for the difference and sum resonances);
and the skew gradient `K2 y + J2 x` of the closed orbit in the sextupoles, a static skew
quadrupole of order 3 with its own chromatic terms.

One-turn maps given to `normal()` start on the closed orbit of a Twiss of the same lattice
(`common.orbit`): `normal()` takes the constant part of the map as the closed orbit, and a map
tracked from the design orbit (closed orbit of order 3 here) is analysed about a point that is not
its fixed point (measured, bend and sextupoles: `q1` shifted by 9e-7, `f3000` by 6.5e-6).

In the coupled lattice (vertical bend, skew sextupoles) the skew gradient `K2 y + J2 x` of the closed
orbit couples the planes. The chromatic quantities are therefore compared with `kinematic-model`:
a linear 4D model of the same thin sources at momentum `delta` (drifts `l/(1+delta)`, sextupoles as
the gradients of the orbit `x0 + D delta`, bends as `exp(delta G)` with `G` the kinematic source),
eigenmodes by Edwards-Teng (Sagan-Rubin), `delta`-derivatives by centred differences extrapolated
by Richardson. Without bends, with a static skew quadrupole, the model reproduces the native
eigenmode chromaticity, chromatic beta and phase to 2e-11, 7e-10 and 3e-10; on the uncoupled
lattices it reproduces the closed forms above to 2e-10, 4e-9 and 6e-10.

`f3000` of the coupled lattice: mode 1 has a `y` part (amplitude of order the skew gradient
`J2 x0`, order 3), so the `J2 x^2 y` term of the skew sextupoles contributes. The projected sum
evaluates the whole sextupole Hamiltonian `Re[(K2+iJ2)(x+iy)^3]/6` on the mode-1 amplitudes
`x = (A11-iA12)/2`, `y = (A31-iA32)/2` of the native normalizing map (equal to C13 to 1.6e-15
without coupling). Before it the remainder was 2.1e-5 and scaled as `sskew^2`, independent of the
vertical bend and of the normal sextupoles; after it 7.6e-9, order 3.

The order-3 `f3000` remainder (1.0e-8, the same with and without sextupoles) has two sources,
derived and measured separately:

- the native thin bend is a Strang splitting `exp(:B/2:) exp(:A:) exp(:B/2:)`, `A = a x` (kick),
  `B = -a x pz` (the exact half rotation is the flow of `-(a/2) x pz`: `x pz` and `px^2+pz^2` are
  invariant). Its generator is `A + B + {A,{A,B}}/12 - {B,{B,A}}/24 + O(a^5)` with
  `{A,{A,B}} = a^3 x ((1+delta)^2-py^2)/pz^3`, `{B,{B,A}} = a^3 x (pz^2+2px^2)/pz^2`, i.e.
  `a^3 x (1 + px^2 + py^2)/24` more than the flow of `H`: the constant part is the residual kick
  `-a^3/24` above, the cubic part adds `a^2/12` to the kinematic `x px^2/2`. Measured: native map
  minus `exp(:H + Strang:)`, degrees 0 to 3, order 5 (ratio 1/32 at three angles); degree
  `mo-1` and `mo` of `exppb` are truncated (checked at `mo` 5 and 7);
- the exact drift `L (1-pz)` has `L p^4/8`; seen from the closed orbit `px0, py0` (order 3) it
  gives `L (px^2+py^2)(px0 px + py0 py)/2`, with `px`, `py` and their mode-1 amplitudes constant
  along the drift.

Projected on mode 1 with the sextupoles, bends `(kn x - ks y)(px^2+py^2)(1/2 + a^2/24)` (the
multipole convention `Re[(kn+iks)(x+iy)]`; the other sign of `ks` leaves 5.8e-9 in the coupled
lattice) and drifts, the remainder of `f3000` is 1.9e-12 (bend alone and with sextupoles),
2.0e-12 (coupled lattice), order 5: the Strang term is 1.3e-8, the drift term 7.0e-9.
Thick lattice (`thick-hardware`: thick quadrupoles and sextupoles, vertical bend, skew sextupoles).
`kinematic-reference` evaluates quadrupoles and sextupoles at one point, so its closed forms do not
apply. `exact-model` is a 4D model of the same lattice at momentum `delta` from the exact Hamiltonian
of each element: exact drift; thick quadrupole `-pz + K1 (x^2-y^2)/2` by Strang slices (exact flow
of the paraxial part, flow of `-pz - (px^2+py^2)/(2p)`); thick sextupole `-pz + Re[(K2+iJ2)(x+iy)^3]/6`
by RK4; native thin bend (exact half rotations and kick in the tilted frame, equal to the native map
to 3.5e-18) or the paraxial dipole of the paper. Closed orbit at `delta` by Newton, linear maps from
first-order TPSA, second-order dispersion exact from the closed orbit as a TPSA in `delta`, the other
derivatives by Richardson differences (`h` = 5e-4); eigenmodes and f1001, f1010 by Edwards-Teng with
`R = C+/g` and the formulas of the native optics functions. Measured at `angle = 0.02`:

- paraxial bends against the thick formulas of the paper: chromaticity 3.1e-11, chromatic beta 1.2e-9,
  phase 6.0e-10, second-order dispersion 1.8e-14, chromatic coupling 5.6e-12, at the three angles
  (model floor; the paper's thick second-order dispersion is exact);
- native bends against the native lattice with 16 slices per thick element: 1.9e-11, 1.1e-9, 5.5e-10,
  1.2e-11, 5.3e-12 (floor: 20 RK4 steps per sextupole, 16 slices per quadrupole in the model);
- native lattice with one slice (the block's setting): 3.1e-9, 4.8e-9, 1.7e-8, 2.0e-9, 4.0e-10, order 4
  in the angle (5 for the second-order dispersion), the integration error of the native thick elements:
  it converges in the slices with the order of the method (`dq1`, relative to 64 slices: 2.8e-9,
  1.5e-10, 9e-12 for 1, 4, 16 slices with method 2; 2.0e-9, 8e-12 for 1, 4 with method 4).

The exact `-pz` of the thick quadrupoles matters: about the closed orbit `px0` (order 3) its
curvature `(p^2-py^2)/pz^3` carries `3 px0 D' delta`; with the paraxial quadrupole body the model
leaves 1.3e-9 in `dq1` against the converged native lattice, order 4 (8.1e-11 at half the angle).
So the deviations from the paper in the thick lattice are the exact thin bend (kinematic term, exact
kicks, closed orbit) and the exact kinetic term of the thick elements, nothing else.

Sextupole reconstruction (`sextupoles`): the native lattice is fitted (least squares, two knobs:
normal and skew sextupole strengths) to targets of the paper at the true strengths (chromaticities,
second-order dispersion at `b0`). To first order the bias is `-J+ d` and the residual `(I - J J+) d`,
with `d` = native - paper at the true strengths, predicted by the theory above (chromaticities of the
4D kinematic model, coupled lattice; second-order dispersion of `kinematic-reference`), and `J` the
Jacobian of the paper in the two strengths (exact by differences: the paper is linear in them).
Measured, `angle = 0.02, 0.01, 0.005`: normal bias -1.2468e-3, -6.2768e-4, -3.1457e-4, remainder
2.6e-8, 3.1e-9, 2.3e-10 (order 3); skew bias -1.82e-5, 2.2e-6, -5.4e-6 (it mixes the order-2
chromaticity and order-3 second-order dispersion deviations, hence no definite order), remainder
3.6e-8, 3.8e-9, 5.0e-10 (order 3); the four fit residuals at the solution 2.0e-8, 8.7e-10, 4.0e-11
(order 4). The order-3 remainder of the bias is the order-4 remainder of `d` over `J` (order 1) and
the difference of the native and paper Jacobians (relative order 2).

`native-bend` checks the map identities and these predictions; the seven blocks that compare
native lattices with bends to the paper declare their orders and bounds in `common.laws`
(printed as `LAW` lines in audit mode). All remainders are identical in Lua and C++.

## Curved-model boundary

The full sector Hamiltonian, with reference curvature h and beta0, is
`H=-(1+h*x)*sqrt(1+2*pt/beta0+pt^2-px^2-py^2)+h*x+h^2*x^2/2+pt/beta0`.
`curvature-domain` propagates it with the public native `exppb` API and compares
all six outputs with the native sector body through degree four, for two energies,
both curvature signs, two lengths and both methods. Residuals are about 1e-13.
The body has no fringes in this exact Hamiltonian control.

Its cubic geometric term is `h*x*(px^2+py^2)/2`. A mixed dispersive momentum
translation `py -> py+e*delta*dpy` produces the quadratic chromatic term
`h*dpy*x*py*e*delta`, checked explicitly. This term is absent from the paper's
position-only magnetic error Hamiltonian, even if its linear optics includes
curvature focusing. The native model should retain it.

On the full LHC this term is the bend body part of the B77 deviation from the
paper (see the frozen LHC reference above), with the bend edges and the kinetic
coupling of the closed orbit: all three are derived and asserted there.

## Numbered coverage closed

`equations.json` lists every numbered equation: 53 in the text, 52 in A, 101 in B
and 93 in C, 299 in total. Each has an executable prediction, operator identity,
application or printed-formula audit. Intermediate derivations may be covered
through the equivalent defining/final identity; they are not represented as 299
independent literal transcriptions. The verifier enforces completeness.
All equation families are covered within their stated assumptions and orders.
The original ESRF/EBS measurement/lattice inputs are unavailable; the named
synthetic and frozen LHC references provide the accepted figure substitutes.
