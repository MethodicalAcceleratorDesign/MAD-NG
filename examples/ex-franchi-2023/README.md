# Franchi–Liuzzo–Martí (2023): optics validation examples

Executable physics benchmark based on
[arXiv:1711.06589v4](https://arxiv.org/abs/1711.06589v4),
*Analytic formulas for the rapid evaluation of the orbit response matrix and
chromatic functions from lattice parameters in circular accelerators*.
The equation inventory and precise scope are in [coverage.md](coverage.md).
This directory is self-contained for its synthetic cases and does not modify MAD-NG sources.
All numbered equation families have executable coverage within the stated assumptions; `equations.json` assigns each of the 299 equation IDs to its control. Definitions, intermediate derivations, inverse closure and independent physical predictions are distinguished.

## Run

From this directory, with a MAD-NG executable:

```sh
/path/to/mad-franchi-2023 -q ex-franchi-2023.mad
/path/to/mad-franchi-2023 -q ex-franchi-2023.mad chromatic,coupling cpp
/path/to/mad-franchi-2023 -q ex-franchi-2023.mad response lua
/path/to/mad-franchi-2023 -q ex-franchi-2023.mad machines cpp
```

Argument 1 selects `all` (default), one block or comma-separated blocks.
Argument 2 selects `both` (default), `lua` or `cpp`.
`all` runs the thirty-seven default blocks; `machines` is a separate, optional study.
A failed numerical comparison or an unconverged fit exits with an error.
The runner writes diagnostics to stdout and creates no output files.

The current evidence (`verify.py --lhc`, 2026-11-27) uses the MAD-NG 1.2 release
candidate, source `e486488f`, binary SHA-256 `5c0d9ad2dfad436b...`. It includes the
four corrections in [findings.md](findings.md). Its binary remains outside the repository. Re-running with a
different executable tests that executable: no project source modules are
reloaded by the runner. The verifier records the supplied binary and build manifest.

## Blocks

| Block | Independent reference and checks |
|---|---|
| `linear` | Explicit hard-edge 4D transfer matrices; tunes, betas and phases for four ring configurations, including thick quadrupoles. |
| `orbit` | Green functions and a separate 4D closed-orbit solve; four ORM blocks, coupled and uncoupled, plus finite corrector probes. |
| `response` | Literal Eq. (14), an equivalent resolvent derivative, TPSA corrector × quadrupole derivatives; skew response, beta beating and phase response. |
| `chromatic` | Eqs. (24), (31), (35), (37) and the uncoupled specialization of (43)/(45); normal/skew sextupoles and horizontal/vertical dispersion. Coupled dispersion is also checked against a full 4D resolvent. |
| `coupling` | Eq. (10), signs of the skew field, perturbation remainder under halving, TPSA/FD derivatives of both geometric and chromatic coupling RDTs. |
| `thick` | Closed-form beta integrals, independent Simpson integration, Eq. (C59) and joint thick-skew ORM integrals against mixed TPSA derivatives. |
| `correction` | Recover an injected normal and skew quadrupole error from 24 ORM observations using `match`. Compare exact TPSA Jacobians with FD+Broyden. Targets come from the independent 4D model. |
| `sextupoles` | Recover normal/skew sextupole strengths from chromaticities and second-order dispersion using a parametric TPSA Jacobian. Targets are analytic (paper formulas); the bias of the native fit and its residuals are predicted by least squares, `-J+ d`, from the kinematic deviation `d` (remainder order 3, residuals order 4). |
| `paper-audit` | Expose the Eq. (9)/(C61) normalization inconsistency and distinguish the joint integral in (C63) from the factorization in (C71). |

Additional blocks extend the physical and algebraic checks:

| Block | Added route |
|---|---|
| `canonical-tracking` | Native 6D Poisson brackets through degree 3 and forward/backward identity through degree 4; methods 2/4, thick magnets, a TPSA knob, combined fields and dipole faces/fringes. |
| `conventions` | Tilt versus normal/skew field rotation, full third-order maps. |
| `normalform` | Native one-turn reconstruction, truncated B-matrix ORM, focusing RDTs and exact beta identity. |
| `chromatic-coupling` | B77 direct/F terms, zero-geometric limit, exact TPSA and off-energy controls, perturbation orders. |
| `chromatic-basis` | Independent B77-to-generator conversion: frame bracket (the orbit bracket is absorbed by the closed orbit frame of `gnf`), four lattices, distributed skew errors, both signs; every lower-order input is checked separately. |
| `generators` | Public `normal():analyse()`, `gnfu`, `haml`: chromatic coupling and geometric sextupole lattice sums, using native Twiss optics. |
| `second-order` | Native mixed normal/skew generator coefficients, both source orders, coincident sources, both skew signs and canonical energy-linear controls; literal B78 kept as a failing alternative. |
| `chromatic-brackets` | Public canonical maps and normal forms for all degree pairs contributing to quadratic chromatic terms; source order, signs, tune-denominator derivative and reduced-map control. |
| `joint-calibration` | Joint recovery of twelve magnetic errors, twelve BPM gains, six BPM rolls, two corrector gains and four corrector rolls from 48 ORM values; plane-gain gauges, weighted full rank and noise projection. |
| `native-bend` | Native thin bend against the exact flow of `angle*x*(1-pz)` (order 3) and against the paraxial dipole of the paper (order 1, kinematic term). Lattices at three angles: each deviation from the paper has its order (closed orbit 3, dispersion 3, beta 3, chromaticity, chromatic beta and phase 2, `f3000` 1), and the paper corrected by `kinematic-reference` (exact kicks of the bend, closed orbit seen by the quadrupoles and sextupoles, kinematic chromatic source) leaves a remainder of order 4 or 5 (order 3 for `f3000`); the coupled lattice is compared with the 4D model of `kinematic-model` (Edwards-Teng eigenmodes) and its `f3000` with the sextupole Hamiltonian projected on the coupled mode 1. The native bend is a Strang splitting (term `angle^3*x*(1+px^2+py^2)/24`, map checked at order 5); with it and the closed orbit seen by the exact drifts, `f3000` is complete at third order (remainder order 5). |
| `distributed-generators` | Distributed thick normal/skew quadratic and cubic generators, combined quadrupole/sextupole fields, exact source integrals and integration-order limits. |
| `overlapping-sources` | Coincident/partially overlapping finite corrector and quadrupole fields; normal/skew mixed derivatives, exact at every method and nslice. |
| `paper-integrals` | Literal focusing/defocusing/drift and orthogonal-dispersion expressions from Appendix C versus their defining integrals. |
| `orm-probes` | A48-A52 sextupole feed-down: first-order one-sided bias and second-order symmetric-probe cancellation. |
| `offenergy-fit` | Equations 49-53: batched off-energy ORM/dispersion and chromatic beta/phase/RDT/D2 reconstruction of four sextupole errors. |
| `curvature-domain` | Native curved-sector body versus the full canonical Hamiltonian through degree four; explicit kinetic-curvature contribution absent from the magnetic-only reference. |
| `calibration` | BPM/corrector gain gauge, native SVD and anchored thirteen-gain fit from one Twiss. |
| `distributed-fit` | Twelve distributed normal/skew errors, noise-free and noisy ORM reconstruction; native SVD conditioning and linearized noise prediction. |
| `coupled-dispersion` | General coupled second-order dispersion and the truncated B-matrix route. |
| `hamiltonian` | General field coefficients, rigidity/feed-down expansions and chromatic second-order Poisson brackets. |
| `integrals` | Joint hard-edge polynomial/exponential integrals versus independent Gauss quadrature. |
| `thick-hardware` | Thick sextupole chromatic functions and finite-corrector ORM derivatives. The deviations of the native lattice (thin native bends) from the paper are derived with `exact-model` (4D model from the exact Hamiltonian of each element): paraxial bends give the thick paper formulas back, native bends the native lattice (remainder: integration error of one native slice, order 4 in the angle; 16 slices: the model floor). |
| `bends` | Sector and combined-function body transport and integration-order checks. |
| `harmonics` | Actual scalar tracking and simultaneous harmonic fits, independently of the coupling extractor. |
| `paper-audit-extra` | Reproducible counterexamples for other inconsistent printed formulas. |
| `paper-audit-b8` | Plane-selection and source-phase counterexamples for B85/B87. |
| `paper-audit-otm` | Bias from the C87 spatial-mean extraction heuristic. |
| `finite-integrals` | Exact double integrals and the small-phase order of C50. |

`common.mad` constructs the rings and counts native commands. `reference.mad`
implements scalar analytic references without calling MAD-NG optics, eigensolvers
or matrix inversion. The Gaussian solve, transport matrices and optics propagation
are separate implementations used as references. `generators` and `second-order`
use native Twiss optics as inputs to the literal lattice sums; all normal-form
construction and generator extraction use the public MAD-NG API. Tracking harmonic
fits use native complex-matrix `solve`. See [generating-functions.md](generating-functions.md).

## Physical model and conventions

The small test lattice is a periodic FODO channel, six 8 m cells by default, with
integrated strengths `Kf=0.18 m^-1`, `Kd=-0.16 m^-1`. It is an optical periodic
model; it does not represent a surveyed geometric ring. Analytic fractional tunes
are approximately `(0.7733591044, 0.5305301700)`. Other configurations change the gradients, use finite-length quadrupoles, or
double the cell count so the phase advances by more than one turn. Markers are both upstream and
downstream of the correctors to exercise the phase wrap at the ring origin.

Method 2 is the default. `thick-hardware` also uses method 4 to compare a
distributed sextupole with its exact integral; `bends` checks both integration orders. Thin-element references are exact at the specified
linear/Taylor order. Thick quadrupole references use the exact quadratic flow.
Fringes are disabled for the synthetic thick elements, consistently with the
hard-edge assumptions of Appendix C. No element-specific integrator optimization
is introduced.

Thin bends use the native MAD-NG multipole with angle and `lrad=0` (vertical bend by tilt): the
field kick between two exact half rotations of the frame, the flow of
`H = angle*x*(1-pz)` up to `angle^3`. The dipole of the paper is its paraxial limit
`pz ~ 1+delta` (`K0 << 1`). The difference is the kinematic term
`angle*x*(px^2+py^2)/(2*(1+delta))`: every comparison of a native lattice with bends to a
formula of the paper therefore carries a deviation, which is not a defect of either. These
comparisons run at three angles (1, 1/2, 1/4) under `common.laws`: the deviation must stay below
a bound and decrease at least with the declared order (2 for chromatic quantities, 3 for
dispersions, 1 for geometric third-order terms and for the sextupole fit). `native-bend`
derives the term and, with `kinematic-reference`, predicts the closed orbit, first and second-order
dispersion, beta, chromaticity, chromatic beta and phase, chromatic coupling and `f3000` of the
native lattices from it (`f3000` complete with the Strang term of the native bend and the closed
orbit in the exact drifts); `kinematic-model` gives the same quantities for the coupled lattice from a
linear 4D model with Edwards-Teng eigenmodes, and `exact-model` for the thick lattice of
`thick-hardware` from the exact Hamiltonian of each element. One-turn maps given to `normal()` start on the closed
orbit of a Twiss of the same lattice (`common.orbit`).
They generate off-momentum orbit while keeping the nominal reference orbit zero.
Their integrated angles need not sum to `2*pi`; curved-body focusing, survey
closure and dipole fringe physics are outside these synthetic comparisons.

- `K`, `J` are integrated strengths. Element `knl`/`ksl` use the usual factorial
  convention; the native field evaluator performs the division by `n!`.
- A positive horizontal/vertical corrector adds positive canonical `px`/`py`.
- The references use physical `delta = (p-p0)/p0`. Native TPSA variable 6 is `pt`.
  At zero offset, `d/d(delta) = beta0*d/d(pt)` and
  `d2/d(delta)2 = beta0^2*d2/d(pt)2 + beta0/gamma0^2*d/d(pt)`.
  The proton energy is 1.2 GeV to make these conversions observable.
- Native `dq1`/`dq2` are converted from `pt` derivatives before comparison.
- `mu` is reported by MAD-NG in turns; the paper's phases are in radians.
- Parameters retain MAD-NG's native order-1 representation. `po=2` allows
  mixed parameter monomials in the map variables.
- A coefficient with exponent 2 is multiplied by `2!` to obtain a derivative.
  The mixed corrector × field coefficients have no extra factorial.
- The coupling comparison explicitly uses `f_MAD = -conj(f_paper)`. It checks
  both RDTs, positive/negative skew fields and all six BPMs. This convention
  conversion is not a fitted complex scale.
- First-order formulas are checked by their perturbation remainder as well as
  by a numerical tolerance. The paper's reported percent errors are not used
  as blanket tolerances for native MAD-NG derivatives.

## Paper audit

Equation (9) and Eq. (C61) differ by a factor eight for the focusing RDTs.
The benchmark uses the normalization of (C61), cross-checked through the linear
beta-beating identity, and keeps the discrepancy visible in `paper-audit`.

The factorization in Eq. (C71) is not an identity for the joint integral in
Eq. (C63): in general `mean(X*Y) != mean(X)*mean(Y)`. On the finite quadrupole
used here the discrepancy is about `9.50e-3 m`. Joint integration is independently
converged; the thick ORM comparison also uses the joint product. Any intended
additional factorization approximation should be distinguished from the original
integral before assigning a physical accuracy tolerance.

## Optional real-machine study

`machines` reads the existing sibling datasets `../ex-lhc/` and
`../ex-fcc_ee-chroma/`. It does not convert sequences, write lattice files or modify
those datasets. Missing files cause an explicit error. It follows the FCC-ee setup
from `match_2ndchroma.mad`, including its thirteen existing `nslice=3` overrides,
`nocharge=true` and disabled RF. Those overrides are part of the input study.

For LHC B1/B2 and FCC-ee it compares a quadrupole tune derivative from TPSA with a
finite difference, and reports the difference from the thick beta-integral formula.
Both transverse projections of each normal mode are retained. Only the initial
map and selected quadrupole rows are saved. The real-machine comparison reports
model discrepancies; it does not impose the ideal synthetic accuracy on a lattice
with closed orbit, feed-down or other physical contributions.

## Calls and timings

The counters record top-level `twiss` and `track` commands, including FD probes
and rejected optimizer trials. Internal passes inside a Twiss are not counted as
additional Twiss calls. The fit counters are cross-checked with `match.ncall`.

The initial synthetic fits use four Twiss calls with TPSA versus ten with
FD+Broyden for the linear error model, and two calls for the sextupole model.
These are case-specific results, not a general optimizer performance claim.
The twelve-error distributed fit takes four calls without noise and five with
the chosen deterministic normalized noise of `1e-6`. Its Jacobian condition
number is about 19.8; the noise-induced parameter shift agrees with the native
SVD linearization. The separate `calibration` block fits twelve BPM coordinate gains and one
corrector gain, after fixing the other corrector gain to remove the global
scale ambiguity. It uses one Twiss and four inexpensive fit evaluations;
those fit evaluations do not repeat the physics.
CPU times include analysis and may contain JIT compilation. They are diagnostics;
a performance claim needs warmed, alternating measurements under controlled load.

## Figures and evidence for the Practical Guide

The optional report generator writes raw values, vector figures and a consolidated
PDF. It requires Python 3 with `reportlab` and `pypdf`, plus `gnuplot` with
`pdfcairo` support. It does not require matplotlib.

```sh
python3 report.py --mad /path/to/mad-franchi-2023 --output /path/to/results
python3 report.py --mad /path/to/mad-franchi-2023 --output /path/to/results --lhc
python3 report.py --output /path/to/results --reuse-data
```

`export.mad` adds diagnostic markers at 0.25 m spacing in the thin synthetic
lattice. The 192 sample positions avoid field boundaries. All displayed values
are written to `data/*.tsv` with 17-digit precision. Sorted plotting views retain
every value; they only group each observable so gnuplot can connect its points.
The residual display floor is documented and does not change the raw values.

The report contains overlays and residuals for the ORM, its field Jacobian,
dispersion and its second derivative, chromatic beta/phase, and geometric coupling.
It also shows perturbation-order scans, thick versus midpoint formulas, the joint
integral audit, and every Twiss evaluation used by the synthetic correction fits.
The observer hook used to record fit evaluations is inactive during normal tests.

`--lhc` additionally runs `export-lhc.mad` against the frozen LHC B1
model in `lattice/`, unpacked into the output directory with hash verification. One baseline Twiss supplies beta/phase; one batched parametric Twiss supplies
the four field-response vectors at 609 BPMs. The source is `MQY.B5L2.B1` and the
selected correctors are zero-length elements. The analytic correction integrates
joint Green products through the source quadrupole, retaining the midpoint result
as a separate approximation. The figure zooms 0-2.5 km; the data covers the full
ring. Residuals are normalized by each vector's global peak, not by individual
entries near zero. No measured ESRF data or ESRF model is implied.

`manifest.json` records file/binary hashes, numerical maxima and fitted asymptotic
orders. `data-provenance.json` records the executable and exporter hashes at
numerical export; `--reuse-data` verifies those data hashes before plotting.
`figures/*.pdf` are individual vector figures suitable for the guide;
`figures/*.gp` records the rendering commands. The chapter material and its scope
are outlined in [guide-notes.md](guide-notes.md).

For all additional figures and the equation findings, use:

```sh
python3 report-extra.py --mad /path/to/mad-franchi-2023 --output /path/to/results --lhc
```

The extended report includes native generator comparisons, the B78 sign control
and the distributed noisy fit. In `gnf-api-*.tsv`, column 5 records the full
complex residual even though columns 3/4 show magnitudes. Other extended tables
use column 5 for the named alternative. Separate data manifests record the
executable used for each export.

## Verification certificate

Run the suite in four fresh processes (Lua/C++, JIT on/off), validate its
negative controls and compare the native numeric exports bit for bit:

```sh
python3 verify.py --mad /path/to/mad-franchi-2023 --output /path/to/new-verification
python3 report-extra.py --mad /path/to/mad-franchi-2023 --output /path/to/new-verification --reuse-data
```

The verifier output directory must be empty, preventing stale data from becoming
evidence for a new executable. `verification.json` records the binary and suite
hashes, available source-build manifest, per-observable maximum errors and
tolerance fractions, command counts, negative controls and data hashes. A
source/binary change during verification invalidates the run. `--no-exports`
omits the additional exports; this reduced scope is recorded explicitly.

The catalog distinguishes lattice tracking/optics, canonical-map controls and
algebraic checks. Comparison counts include the reference consistency checks
inside each block; they are not a count of independent physical observables.
Canonical and algebraic checks use the shared TPSA machinery; changing `cmap`
does not provide a second implementation of that machinery.

Twiss/track wrappers require one surviving particle and valid map data. BPM
coverage is checked before entering comparison loops. Sensitivity controls
remove BPM data, reverse phases/skew signs, corrupt energy conversion, add a
wrong linear kick, remove sextupoles, and omit the frame/orbit conversion terms (orbit: `chromatic-brackets`). Each must fail its intended numerical
or coverage check in both engines. A crash or unrelated exception does not
count as detecting the fault.

The default reference workflow excludes real machines. Add `--lhc` explicitly
only when proceeding to that separate application.

The recommended two-command workflow above runs the numerics once and renders
all figures from the certified exports. The 37 default blocks make 11,440
comparisons per engine (the blocks under `common.laws` run at three angles); `--lhc` adds 72
chromatic-basis and 80 body/cell comparisons, for 11,592 in each of four fresh processes. Comparison
counts include lower-order and structural checks. Nine negative controls must
fail for the intended reason in each engine, including an omitted canonical
time kick. A passing suite with missing BPM rows is explicitly rejected.

The optional LHC case runs the native lattice (no element replaced) with methods
2 and 4. Global tracking is centered on the native nominal closed orbit; the
origin normalization point is explicitly saved. The common-frame API bridge uses
native lower-order inputs. The paper B77 differs from the native one by 3.42e-6
(f1001); `lhc-native-reference` derives the missing terms from the exact
Hamiltonians (bend body, bend hard edges, kinetic coupling of the nominal closed
orbit made by the rbends of the lattice file) and the checks assert the paper plus
these terms (B77 to 3e-11, full generator to 4e-11, cubic generators to 1.3e-8
relative). Quadrupoles use 8 slices for the kinetic integral. Figures show the
paper, the native value and the paper plus native terms; see `findings.md`.

`joint-calibration` uses four correctors and six two-plane BPMs. One horizontal
and one vertical corrector gain are fixed to define the scales. The unanchored
Jacobian has two exact plane-gain null directions at the uncoupled start.
The anchored weighted 48-by-36 Jacobian has full rank (condition about 451 in
the stated native units). Targets use the independent coupled scalar resolvent,
followed by explicit corrector/BPM rotations and gains. Each fit evaluation uses
one native parametric Twiss; instrument derivatives use the exact chain rule.
Each residual result retains its own Jacobian so restored trials remain consistent.
Four calls recover the noise-free injections, and five fit either noise level.
Heterogeneous row weights are paired with inverse-weight measurement noise;
native SVD predicts both parameter shifts and the weighted residual floor.
Halving the noise divides the nonlinear prediction remainder by about four.

For noisy least squares these examples explicitly use `objective.bstra=0` to
select the minimum quadratic cost. The default strategy also considers the
number of satisfied constraints and describes a different selection objective.
The supported cost stopping options are `tol` and `rtol`.

`offenergy-fit` batches the two energy offsets into one Twiss command. Its ORM
system also includes physical-momentum dispersion. Alternative systems use
chromatic beta or phase, both complex coupling RDTs and second-order dispersion.
Three fit calls recover the off-energy system; two suffice for each chromatic
system. Two additional batched commands generate the native closure targets and
check the symmetric derivative relation in Eq51. These are inverse-closure
applications; the independent physical references are in the other blocks.

The full numbered inventory and its physical boundary are documented in
[coverage.md](coverage.md). The exact original ESRF/EBS figure inputs are not
supplied; the named reference lattices are the accepted substitutes.

## LHC canonical maps and ATS Lie audit

`--lhc` now also checks the real MB, MQ and MS bodies against Hamiltonian Lie
compositions, and a 106.897 m B1 cell with its original fringes for 6D
symplecticity and backward tracking. The complete native cell coefficients
through degree four (including a sextupole knob) agree bit for bit between Lua
and C++ with either JIT setting. They are part of the `verify.py --lhc` evidence above;
no production changes were required for these additions.

[lie-tracking/README.md](lie-tracking/README.md) supplies the separate 146-check
ATS slides 19-26 audit, its illustrated renderer, the LHC normalization scales,
and a final report assembler. The constant-field finite-jet limitation is an
explicit expected-limitation diagnostic. Neither that PASS nor a canonical
fringe-map check is presented as proof of physical correctness in all regimes.
