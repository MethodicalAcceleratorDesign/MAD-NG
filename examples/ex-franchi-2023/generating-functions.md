# Public normal-form API and conventions

`generators.mad` uses `twiss` for beta, phase and dispersion, `track` for the
one-turn map, and `normal(map):analyse('all')` for the generator and Hamiltonian.
The independent references are the thin-source sums from B71 and C13. No
normalization map, eigensolver or homological equation is reimplemented here.

The geometric sextupole coefficient is

    f3000 = -sum(K2 * beta_x^(3/2) * exp(3i*Delta_phi_x))
            / (48 * (1-exp(6i*pi*Qx))).

At zero geometric coupling, the chromatic coupling numerator is

    sum((K2*Dy + J2*Dx) * sqrt(beta_x*beta_y)
        * exp(i*(Delta_phi_x +/- Delta_phi_y))) / 4.

Dividing by `1-exp(2i*pi*(Qx +/- Qy))` gives the corresponding generator
coefficient. MAD-NG's dispersion and energy coefficients use `pt`; multiplying
by the reference velocity converts the first derivative to physical `delta`.
The geometric sextupole uses no energy conversion. Both conjugate coefficients
and `haml` are checked, not just magnitudes. The linear coupling extractor uses
`f_optfun=-conj(f_paper)`; the generator convention is calibrated separately.

## Coasting extraction

Only the four transverse variables are transformed to complex phasors in a
coasting normal form. `t,pt` remain real. To integrate the transverse vector
field, a monomial of transverse degree `r` and energy degree `d` must be divided
by `r`, not by `r+d`. The longitudinal field must not enter the transverse
complex integration. Commit `1efacd8f` corrects this caller in `gphys`; the
underlying TPSA primitives and parameter allocations are unchanged.

The regression constructs a known real normalizer with public `exppb`, forms
`M=A*R*A^-1`, and calls the public normal-form API. For
`A=exp(:0.02*x*y*pt:)`, the four generator coefficients with one power of `pt`
are `-0.005`. The old extractor returned `-0.0033333333-0.0008333333i` for all
four, violating conjugate reality. The normalizer itself was already correct.
The tests also cover `pt^2`, `pt^3`, knob orders 0-2, and a genuine 6D rotation.

## Second order and B78

`second-order.mad` injects independent normal and skew quadrupole knobs through
native elements. Native Twiss optics supply the reference coefficients and
source phases. The benchmark compares both first derivatives before comparing
the mixed second derivative of `gnfu` and `haml`.

The Poisson bracket is fixed by B82 and independently checked with native TPSA
brackets in `hamiltonian.mad`. In these first-order conventions the physical
mixed coefficient agrees with the ordered-source term **minus** the two B78
correction brackets. Keeping the printed plus signs disagrees. Both source
orders, coincident sources and both skew signs are included. Coincident sources
remove the ordered-source contribution and isolate the correction brackets.

A second set uses real quadratic Hamiltonians with a skew term proportional to
`pt`, propagated through public `damap:exppb`. This supplies the canonical time
kick as well as the transverse kick, and checks the energy-linear mixed
coefficient through the same public normal-form API. It is an explicit
Hamiltonian control, not a claim that magnet strengths may depend on particle
coordinates in the element interface.

These checks cover geometric and energy-linear quadratic-error Hamiltonians.
They do not establish every nonlinear chromatic contraction in B80-B88.
The common thin-lattice basis is checked in `chromatic-basis`; the realistic-lattice model boundary is checked separately below.

## Nonlinear chromatic brackets

`chromatic-brackets` tests the three degree pairs that can produce a transverse
quadratic term linear in energy: 3+1, 1+3 and 2+2. Real Cartesian multipole
Hamiltonians are propagated by public `damap:exppb`, independently of the
complex coefficient sums used as references. Both source orders and field signs
are checked. A rotation with tunes linear in `pt` checks the derivative of the
resonance denominators. Composing `A^-1*M*A` independently verifies that the
selected mixed transverse coupling terms have been removed.

The geometric dipole control uses the formal amplitude `e^2`. This keeps its
translation out of the map's first-order factor; its physical amplitude is
`e^2`, and the tested mixed coefficient is `e^2*d*pt`. Parameter identity
buffers keep their usual order 1.

`haml` applies the nominal linear rotation to the extracted generator. When
tunes depend on energy, the tested projection therefore includes the outer
denominator derivative carried by `gnfu`. It should not be confused with the
energy derivative of the unprojected source Hamiltonian alone.

These controls fix the B78 operator convention. Applying it on top of B77
requires a common orbit/normalization reference and removal of terms already
represented by energy-dependent optics or sextupole feed-down. The examples
do not prescribe adding another correction to the production physics.

## B77 and the full generator

`chromatic-basis` predicts the coefficient linear in a distributed skew-error
amplitude `e` and physical energy offset `delta`. It uses the existing scalar
reference optics and literal B77 lattice sums. It does not read the native mixed
generator coefficient, or any native lower-order coefficient, into its prediction.

At the zero-orbit, uncoupled reference point, write `E` for the geometric
quadratic coupling generator, `D` for the chromatic quadratic focusing generator,
`R` for the phase rotation needed by the triangular CS convention, `T` for the
linear generator of the mixed dispersive translation, and `S` for the geometric
cubic sextupole generator. With `B(A,B)` denoting the half Poisson bracket in B82:

    G_e,delta = f_B77 - B(D-2R,E) - B(T,S).

`R_1100=-2*Re(D_2000)` and `R_0011=-2*Re(D_0020)`. The first bracket converts
the energy-dependent CS frame to the fixed frame used to extract `gnfu`. The
second restores the nonlinear dispersive translation in the full normalizer.
The nominal linear dispersion is already in the left linear factor and must
not be included again.

The focusing input follows from B35 and the canonical identity
`d beta/ds=-2*alpha/(1+delta)`. If `b=beta_delta/beta`, then
`D_2000=(alpha*b-alpha_delta)/8+i*b/8`, with the conjugate coefficient for
`0200`; similarly in the vertical plane. The reference evaluates these spatial
and energy derivatives analytically. The dispersive translation uses the
independent Green responses to each skew source. `S` uses the cubic field sum.

Every focusing, geometric-coupling and sextupole input is checked separately
against the public native API before the mixed coefficient. Both the intrinsic
normalizer `A1*A2` and the full `A0*A1*A2` are tested. The four reference lattices
include distributed errors, both skew signs, both sextupole signs and phases
spanning more than one turn. Removing either bracket must fail the sensitivity
controls. This comparison is at a stated Taylor order, not at an empirically
chosen finite skew amplitude.

B77 already differentiates the energy-dependent optics and includes sextupole
feed-down. B78 cannot be appended as an extra physical kick without first
establishing this common basis and removing overlap. On a real lattice the
Taylor map must be computed about its physical closed orbit, and the initial
normalization point must be explicitly saved before comparing coefficients.

## Frozen LHC reference

`lhc-chromatic-basis` retains the original native physical model and a named
magnetic reference control. The latter replaces all bends by cached native
isolated-element maps, discarding transverse monomials above degree one and
nominal transverse offsets. Full energy dependence is retained. Its transverse
map defines a 4D coasting control; the retained time coordinate is not claimed
to complete a canonical 6D map.

The global native Taylor map is centered on the physical nominal closed orbit.
Raw complex mode waves from the public Twiss normalizer, with the initial mode
phase removed, supply optical kernels without subtracting large unwrapped
phases. Thick sextupoles use midpoint quadrature for method 2 and two-point
Gauss quadrature for the cubic Taylor sector of method 4.

Both models check the common-frame API bridge using native lower-order inputs.
Only the magnetic reference control asserts an independent source-sum prediction
of the full mixed generator: geometric coupling/cubic sources and mixed
Green-function dispersion are checked separately. The full-model magnetic B77
remainder is reported explicitly. Curvilinear kinetic and fringe contributions
are not silently absorbed into the reference or called paper typos.
