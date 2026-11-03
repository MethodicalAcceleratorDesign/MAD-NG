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
The latter still needs a full native lattice control with a common B77 basis.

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
