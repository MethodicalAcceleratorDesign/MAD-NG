# Lie / tracking: ATS slides 19-26

Standalone diagnostics using only the public MAD-NG API. The repository sources
and the original PDF are unchanged.

```
/path/to/mad -q check-lie.mad cpp
/path/to/mad -joff -q check-lie.mad lua
python3 verify.py --mad /path/to/mad --output /path/to/empty-results
```

The verifier runs Lua/C++ with JIT on/off in fresh processes, requires every
numerical assertion to pass, checks that diagnostic rows agree between the two
tracking engines, and records source/binary/log hashes. `--slides /path/to.pdf`
optionally records the source document hash. It does not need the slides to run.

The suite includes **expected limitation checks**: a cubic polynomial Hamiltonian
with a constant vector-field component does not produce the correct low-order
flow jet at a low working order. A successful diagnostic run reproduces that
counterexample, then verifies guard-order convergence to the known closed flow.
It does not certify the low-order result as correct. If this operator behavior
changes, that expected-limitation assertion must be reviewed.

Other controls cover the exact drift, canonical relative-time translation,
nominal/parametric sextupoles, identical DKD Lie compositions versus tracking,
continuous-flow convergence, ten independent second-order sextupole coefficients,
and off-axis working-order convergence. The parameter order `po` and its
mixed-monomial limit `ko` are both set explicitly in the second-order knob
control. The sextupole method is set on the element so that its automatic
minimum integration order does not override the method-2 convergence control.


Render the three-page illustrated report without rerunning physics:

```
python3 report.py --evidence /path/to/results --output /path/to/report
```

## LHC extension

The parent verifier's `--lhc` option also runs `lhc-canonical.mad` (80 comparisons,
10 tracking calls per process). It loads the frozen lattice, selects the real
MB.A13R2.B1, MQ.12R2.B1 and MS.13R2.B1 strengths, and checks their bodies against
Hamiltonian Lie compositions through degree four. The MQ and MS checks include
relative strength knobs through parameter degree two. The MQ Hamiltonian is
split into the exact paraxial quadrupole and the remaining kinetic drift; it is
not compared with a single exponential of their sum at finite integration step.

A 106.897031806941 m cell, MQ.12R2.B1 entrance to MQ.14R2.B1 entrance, preserves
all original elements and fringes, with a relative MS.13R2.B1 knob. It checks all
15 canonical Poisson brackets through degree three and all six forward/backward
outputs through degree four. Methods 2 and 4 are both exercised. Complete
nonzero coefficients of the cell maps through degree four, including the
parameter, are compared bit for bit between Lua and C++ for each JIT setting.

Residuals use fixed scales (x,y=1 mm; px,py=0.1 mrad; t=1 cm; pt=1e-5; knob=1e-3).
Map coefficients are multiplied by input monomial scales and divided by the
output scale. Bracket residuals are multiplied by 1e-7/(scale_i*scale_j).
This dimensionless reporting prevents large dimensional high-order coefficients
from obscuring errors at the stated physical scales. The tolerances are 2e-11.
The fringing cell check establishes canonical structure and reversibility; it
is not an independent validation of the physical fringe-field approximation.
The independent body Hamiltonian comparisons explicitly disable fringes.

The complete parent run contains 6,443 comparisons per engine (6,279 reference,
84 LHC chromatic-generator comparisons, 80 LHC body/cell comparisons), plus the
146 standalone Lie diagnostics. The magnetic B77 deviation on the full LHC is
now derived (native bend body, bend edges and kinetic coupling of the closed
orbit, `lhc-native-reference`); the former paper-model control with linearized
bends is removed, and these counts date from before that change. The known constant-field Lie limitation remains an
explicit expected-limitation diagnostic, not a correctness pass.

After the parent `verify.py --lhc` and `report-extra.py --lhc --reuse-data`, and
this directory's verifier and renderer, assemble all evidence without new calls:

```
python3 final-report.py --franchi /path/to/franchi-results \
  --lie /path/to/lie-results --output /path/to/final-report
```

## FODO tracking from Hamiltonians

`fodo.mad` builds a 3.9 m FODO cell with thick quadrupoles and two sextupoles.
The Lie path uses only the element Hamiltonians. For each element it translates
the supplied vector field to the incoming reference particle, applies
`exppb` at the working order, composes with the incoming deviations, and
projects to the requested map order. The two orders of guard are additional
**working orders**. The supplied Hamiltonians in this example have degree seven.

```sh
/path/to/mad -q fodo.mad 2 lua
/path/to/mad -q fodo.mad 3 lua
/path/to/mad -joff -q fodo.mad 3 cpp
```

The native reference uses method 8 with 32 slices and checks convergence
against 16 slices. A separate integration composes the supplied field with
the current jet at each RK4 stage and extrapolates in step size. Errors are
maximum coefficient differences scaled by input monomial scales and divided
by the output scale. The initial offsets in (y,p_x,p_y,p_t) are respectively
(x/5,x/10,-x/20,x/5). They specify an injected trajectory through the cell.

For the cubic map with working order five, the errors are about 6.2e-13 at
10 mm and 1.2e-10 at 30 mm. The quadratic map with working order four gives
9.3e-11 and 1.9e-8 at the same offsets. These are measured results for this
cell and these launches. Working-order convergence checks the propagation
of the supplied Hamiltonian. At 10 mm, cutting the supplied Hamiltonian to
degree four before translation leaves about 4.4e-7 of error in the cubic map,
even at working order seven. The two solvers agree on the truncated model.

Planned Practical Guide chapter — **Tracking from Hamiltonians with Lie maps**.
Use this FODO to illustrate field translation at each element entrance,
convergence with guard orders, and the effect of truncating the supplied
Hamiltonian before translation.

The reference integration uses `MAD.rkint.integrate` with a field composition
as its right-hand side. The `order` option selects classical RK4, Butcher RK6,
or Cooper–Verner RK8. The same option selects the stepper in
`rkint.body(element_rhs, {order=p})`. The example installs each adapter in a
named `symint.DKD` slot, selects it with `model='DKD'` and `cmap=false`,
and restores the slot after the comparison. The RHS supplies the complete
body derivative with respect to normalized element position. The usual
tracker handles element boundaries.

The `FODO-RK` rows report the error against the converged Lie flow of the
same supplied field at 10 mm. The `RK-ORDER` rows give the scheme order,
the measured slope for a nonlinear scalar equation with an exact solution,
and the measured slope for the FODO map from two to four steps per element.
All three schemes are also checked in native tracking for forward and
backward maps and for particle agreement with the map constant.

## Track an element from its field equations

```sh
/path/to/mad -q field-element.mad
```

The only model to supply is `rhs`. The example uses the normalized transverse
magnetic field of a straight quadrupole with a sextupole component. In this
body the vector potential has only a longitudinal component, so the
transverse canonical momenta equal the transverse mechanical momenta.
The equations use the exact longitudinal momentum and MAD-NG's relative
time coordinate. The comparison uses a body with fringes disabled.

The script demonstrates three uses of the same equations:

1. Integrate a particle or a TPSA map with RK8. Refine from 4 to 8 to 16
   steps to check the integration of the supplied field.
2. Reconstruct the Hamiltonian with `H = -field:fld2vec()`. Verify the
   reconstruction through field degree six with `-id:vec2fld(H)`, then
   translate the reconstructed field to the incoming orbit and use
   `exppb` with two guard orders.
3. Install `rkint.body` in a named `symint.DKD` slot and track the element
   in a sequence. The adapter integrates with respect to the normalized
   coordinate, so the callback multiplies the derivative per metre by the
   element length. The native tracking body gives an independent comparison.

For a longitudinal profile, supply its dependence on the integration
coordinate to the RK callback. The single Lie exponential in this example
uses an autonomous body field. With a different electromagnetic model, the
user supplies its equations in the chosen coordinates and the entrance and
exit conventions appropriate to that model.

This example can introduce the Practical Guide chapter before the FODO study.

## Mix field-defined and native bodies in an LHC cell

From this directory, prepare the frozen LHC B1 inputs and run:

```sh
python3 ../reference_data.py --output /tmp/franchi-lhc
/path/to/mad -q lhc-rk-body.mad /tmp/franchi-lhc
```

The same `symint.DKD.rk8` entry dispatches to the field callback of each
selected element. Only MB.A13R2.B1, MQ.12R2.B1 and MS.13R2.B1 select the RK
slot. Their cloned elements carry distinct `rk_rhs` functions, retrieved
with `var_get` to avoid evaluation as a deferred attribute. The other
elements of the 106.897 m cell use their native maps. All entry and exit
maps, including the dipole fringes, follow the normal tracking path.

The sector callback uses the canonical body equations for the reference
field. The quadrupole and sextupole callbacks use straight body equations.
The script checks eleven calls per step on each selected element and
compares the cubic map of the entire cell with a refined native reference.
At four RK8 steps per selected body, the normalized coefficient residual
is about 1.1e-13 on this lattice.
