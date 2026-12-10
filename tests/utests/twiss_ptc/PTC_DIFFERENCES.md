# Differences between MAD-NG, MADX-PTC and PTC found with the track tests

Terminology. **PTC** (PTC/FPP) is the library of E. Forest: the code of the repository
fpp_book, the only PTC maintained by its author. **MADX-PTC** is the PTC embedded in MAD-X,
with the setup and the interface of MAD-X (`ptc_create_universe`, `ptc_twiss`, ...): it is not
the same code nor the same settings. The references of the tests are computed by MAD-X, hence
every number of this note is a measurement of MADX-PTC (MAD-X 5.08.01). What PTC does is given
according to its code (fpp_book, `fpp_ptc/code`, routine named), read and not run.

Summary: what each code does, and which one is right (details in the sections).

| | MAD-NG | MADX-PTC (measured) | PTC (according to the code) | best |
|---|---|---|---|---|
| 1. Fringes of a quadrupole or kicker, DKD model | entry and exit fringes are symmetric: they cancel when the length vanishes | applies the exit fringe twice: a kicker of vanishing length still moves the particle by `b1 x^2/8` | one fringe per edge, symmetric (`fringe_STRAIGHTr`): the doubling is not in this routine, it is attributed to the interface of MAD-X | MAD-NG and PTC: a field of vanishing length has no effect. The TKT model of MADX-PTC is right too |
| 2. Thick elements, methods 4 and 6 | Yoshida schemes: the error decreases at the nominal order 4 and 6 with the slices | same scheme as PTC: observed order 2.8 (method 4) and 2 (method 6) | kicks at the nodes of the rules of Simpson and Boole, with positive weights (`INTER_KTK`): order 2 only | MAD-NG: with 8 slices the error is 4e-15 against 5.5e-11. The method 2 is the same in the three codes |
| 3. Gap of the dipole fringe (`fint`, `hgap`), off momentum | the vertical kick decreases as `1/(1+delta)`, as the curvature of the particle | the vertical kick grows as `1+delta` | same as MADX-PTC: the gap term is multiplied by `PZ` (`FRINGE_dipoleR`) | MAD-NG off momentum: the integration of the Lorentz force through a soft edge gives its kick to 6e-7, the other scaling has the opposite slope. The three codes are identical on momentum without edge angle |
| 4. Gradient of a bend in the curved frame | keeps the terms of the expansion needed by the amplitude of the orbits to reach the rounding level (up to 22), and at least the order of the map plus one | truncated at the order 3 by the setup of MAD-X (`sector_nmul = maxnmul+1`) | order 11 by default (`SECTOR_NMUL`) | MAD-NG and PTC, at the rounding level. The truncation at 3 of MADX-PTC costs 2e-7 at 2 cm in a small ring (`h = 0.37`), nothing in a large one, and is not enough for a map of order 4 |
| 5. Thin multipole with an angle (thin bend) | kick of a curved element, with the `pz` of the full momentum | kick with `1+delta`, independent of `px`, `py` | the thin multipole is a plain multipole kick without the terms of the angle (`KICKTR`): these terms come from the conversion of MAD-X | MAD-NG: a chain of thin bends converges to the exact sector bend as `1/N^2`. The codes differ by O(angle^3) |
| 6. Gradient in the wedge of a pole face rotated by `e` | exact in `e`: `k1 tan(e)` | small angle limit: `k1 e` | small angle limit (`MAD8_WEDGE=.TRUE.`, `wedge_coeff`) | MAD-NG: `k1 tan(e)` is the result of the integration of the Lorentz force. The difference is O(e^3) |
| 7. Skew gradient `k1s` of a quadrupole | `k1` and `k1s` always combined into one rotated quadrupole | combined only when there is no other multipole, else `k1s` is a field error; `ksl` is ignored | not concerned: it is the conversion of MAD-X | MAD-NG: the thick map contains the full gradient in all cases |
| 8. Equilibrium emittances with radiation, slicing of the bends | excitation integrated over each slice by the trapezoidal rule with its end correction (Euler-Maclaurin): fourth order in the slices | not measured (the reference of the test is PTC) | trapezoidal rule: the stochastic term is added before and after each step (`radiate_2_probep`), second order | MAD-NG: with 1 slice per bend the emittance is 0.8% above the limit of many slices, against 5.5% with the trapezoidal rule; with 10 slices 8e-5 against 5.5e-4. Same limit for both |
| 9. Dipole terms `k0`, `k0s` of a quadrupole without angle | in the exact map of the quadrupole, with its momentum dependence | `k0` in the kicks: `QUADfh`, method 2, 1 slice, 4.6e-2 on `c56`, decreases as 1/nst^2, 8.5e-6 from MAD-NG once extrapolated | `BN(1)` in the kicks when `B0=0` (`GETMAT7R`); run (fpp_book, `l=1`, `k1=0.5`, `k0=1e-2`, protons of 10 GeV, `pt=1e-2`): 1.0e-4 on `x` and 2.0e-4 on `px` from the exact Hamiltonian (Runge-Kutta) with method 2 and 1 step, method 6 of order 2 (ratio 4.00 per doubling of the steps) | MAD-NG, same case: largest difference on `x`, 5.4e-8 with method 2 and 1 slice, 1.9e-11 by default. With the split of MADX-PTC (fast map, angle 2e-15), the codes agree to 5e-14 |

Context: `track_ptc.mad` compares the first order maps of MAD-NG (`track`, 1728
configurations per element: DKD and TKT models, methods 2/4/6, 1-3 slices, 1 and 6500 GeV,
tilts, total path, with and without orbit, element on/off) with the maps of MADX-PTC
(MAD-X 5.08.01, 2022, `ptc_twiss`; `trackAllKind.madx`, `trackAllKind_macro.madx`,
references `seqx*.txt`). MADX-PTC is used as a comparison, not as an oracle: where both codes
disagree, MAD-NG was checked against a reference converged by slicing (`trackconv.mad`)
or against the analytic/Hamiltonian expectation. Agreement is at rounding level (1e-13 or
better) for the drifts, bends (without gap term), cavities, separators, solenoid,
decapole, dodecapole, and for the quadrupoles, kickers, sextupoles and octupoles when the
differences below are removed.

Protons, total energy 1 GeV unless said otherwise (beta = 0.3459).

## 1. DKD model: the exit fringe of the quadrupoles and kickers is applied twice

A kicker of vanishing length with a fixed field must not change the particle: the entry and
exit fringes of the same field cancel. Test (`ptc_twiss`, `hkicker`, `l=1e-3`,
`kick=l/6` i.e. `b1=1/6 m^-1`, `x=0.1`, `exact=true`, `method=6`, `nst=1`, difference of
the final `x` between `fringe=true` and `fringe=false`; expected `b1*x^2/8 = 2.0833e-4` per edge):

| model | both fringes | entry only (`kill_exi_fringe`) | exit only (`kill_ent_fringe`) |
|---|---|---|---|
| DKD (`model=1`) | +2.0746e-4 | -2.0833e-4 | **+4.1754e-4** |
| TKT (`model=2`) | -8.7e-7 | -2.0833e-4 | +2.0833e-4 |

The exit fringe of the DKD model is twice the expected one, so the net effect is b1 x^2/8
instead of 0. MAD-NG applying its (symmetric) exit fringe twice reproduces the MADX-PTC DKD
model to 2e-14 on the 1728 configurations of `KICK`, `HKICK`, `VKICK`, `TKICK`, `QUAD`,
`QUADf` and `QUADs`. The TKT model of MADX-PTC agrees with MAD-NG to 1.4e-14 with the fringes.
Tests: these elements are compared for the TKT model only (`onlymodel=2`).

## 2. Methods 4, 6 and 8 of the thick elements: the KMK scheme is of order 2

For the TKT model, MADX-PTC methods > 2 reproduce the KMK scheme (kicks at the nodes of a
Boole/Newton-Cotes rule, `KMK[method]` of `madl_symint.mad`; PTC: `INTER_KTK`, kicks of
weights 1/6, 4/6, 1/6 for the method 4 and 7, 32, 12, 32, 7 over 90 for the method 6) to 2e-14 on the quadrupoles
(former option `ptcmodel`, removed). Observed order of this scheme (quadrupole
`k1=0.25`, `l=1.5`, 1 GeV, large orbit, error against a reference converged to 1e-16,
number of slices 1->2->4->8):

| scheme | nominal order | observed order |
|---|---|---|
| TKT / DKD (Yoshida) 2, 4, 6, 8 | 2, 4, 6, 8 | 2.0 / 4.0 / 6.0 / 8.0 |
| KMK 4 | 4 | 3.9, 3.7, 2.8 |
| KMK 6 | 6 | 2.2, 2.0, 2.0 |
| KMK 8 | 8 | 2.0, 2.0, 2.0 |

With 8 slices the error of KMK 6 stops at 5.5e-11 against 4e-15 for TKT 6. The
differences between MAD-NG and MADX-PTC for the methods 4 and 6 (2e-5 to 7e-5 on the quadrupoles,
3e-7 on the sextupoles) are the truncation errors of this scheme. The observed orders of the
schemes of MAD-NG are tested in `trackconv.mad`. Tests: comparison for the method 2 only
(`onlymethod=2`).

## 3. Finite gap term of the dipole fringe (`fint`, `hgap`)

`sbend`, `l=1.5`, `angle=0.075`, `e1=e2=0`, `fint=0.8`, `hgap=0.05` against `hgap=0`,
`y=0.01`, vertical kick `dpy` (entry + exit):

| case | MADX-PTC | MAD-NG | first order (Forest) |
|---|---|---|---|
| `pt=0` | 3.993662e-6 | 3.993662e-6 | 4.0e-6 |
| `pt=+0.01` | 4.108e-6 | 3.883e-6 | |
| `pt=+0.05` | 4.542e-6 | 3.516e-6 | |
| `pt=-0.05` | 3.369e-6 | 4.727e-6 | |

The ratio MADX-PTC/MAD-NG is `(1+delta)^2 = 1+2pt/beta+pt^2` (measured 1.0580, 1.2921 and
0.7128 for the three values of `pt`, expected 1.0579, 1.2916 and 0.7134). The term
grows as `1+delta` in MADX-PTC (PTC: the gap term of `FI0` in `FRINGE_dipoleR` is multiplied
by `PZ`) and decreases as `1/(1+delta)` in MAD-NG, as the angle
`psi ~ fint*g*h` of the fringe follows the curvature `1/rho = h/(1+delta)` of the particle
while the kick is normalized to the reference momentum. The dependence on the edge angles
also differs (`e1=e2=0.2`: MADX-PTC 4.340e-6, MAD-NG 4.519e-6; `e1=0.3, e2=-0.3`: MADX-PTC 4.982e-6,
MAD-NG 5.459e-6; the first order formula `h^2 K1 g (1+sin^2 e)/cos^3 e` gives 4.417e-6 and
4.988e-6): the first order formula is closer to MADX-PTC for these large angles and this wide
gap (`w = 4 fint hgap = 0.16 m`), where the terms of second order in the gap matter.

Checked by the Runge-Kutta integration (`rkint`, damap of order 2) of the Lorentz force
through a soft edge `b F(d/w)`, `F = (1+tanh)/2`, `fint = w/(4 hgap)`, field off the midplane
from Maxwell (`b = 0.365`, protons of 1 GeV): the coefficient of `y pt` in `py`, i.e. the
variation of the vertical kick with the momentum, is

| e | w | integration | MAD-NG | difference | with `1+delta` instead |
|---|---|---|---|---|---|
| 0 | 0.02 | -3.859855e-3 | -3.859296e-3 | 5.6e-7 | 7.7e-3 |
| 0 | 0.01 | -1.929698e-3 | -1.929628e-3 | 7.0e-8 | 3.9e-3 |
| 30 deg | 0.02 | -7.266804e-3 | -7.382303e-3 | 1.2e-4 | 1.5e-2 |
| 30 deg | 0.01 | -3.672928e-3 | -3.702304e-3 | 2.9e-5 | 7.4e-3 |

The kick of MAD-NG, decreasing as `1/(1+delta)`, is the one of the field (difference of third
order in `w` without edge angle, of second order with 30 deg); a kick growing as `1+delta`
has the opposite slope. With the edge angle of 30 deg the linear map of MAD-NG also converges
to the integration as `w^2` (6.5e-5 for `w = 0.01`).
Tests: `SBENDfh` and `RBENDfh` use `hgap=0` (agreement 7e-13), `testBendGap` checks the gap
term alone for `e=0` and `pt=0`, `TestTrackBack:testBendEdgeField` its variation with `pt`
against the integration.

## 4. Multipoles of the bends: expansion in the curved frame truncated at order 3

In a bend with `k1` (and `k1s`), the multipoles are expanded in the curved frame. MAD-X sets
`sector_nmul = maxnmul+1` in `ptc_create_universe` (`madx_ptc_module.f90:161`), i.e. 3 here,
while PTC defaults to `SECTOR_NMUL = 11` (fpp_book `a_scratch_size.f90:212`). MADX-PTC
corresponds to `secnmul=3` of MAD-NG (agreement 5e-14 for DKD, 1e-12 for TKT up to the
method 4 on `SBENDfhs` and `RBENDfhs`, with `hgap=0`). Each term of the expansion is smaller
than the previous one by `h r`, the curvature times the amplitude of the orbit. The default
of MAD-NG (`secnmul=-1`) keeps the terms needed to reach the rounding level for the orbits in
the element, and at least the order of the damap plus one.

Error of the truncation alone (same integration, TKT method 6, 20 slices, against
`secnmul=16`), particle at `x = y`:

| `secnmul` | small ring `h = 0.365`, `k1 = -0.11`: 5 mm | 2 cm | 5 cm | large ring `h = 1e-4`, `k1 = 1e-3`: 5 cm | time per pass |
|---|---|---|---|---|---|
| 3 (MADX-PTC) | 3.2e-9 | 2.0e-7 | 3.2e-6 | 1.3e-13 | |
| 4 | 5.3e-12 | 1.4e-9 | 5.4e-8 | 0 | |
| 5 | 8.8e-15 | 9.0e-12 | 8.9e-10 | 0 | 89 us |
| 8 | 0 | 6e-18 | 6.4e-15 | 0 | 108 us |
| 11 (PTC) | 0 | 0 | 7e-18 | 0 | 136 us |
| default of MAD-NG | 0 | 0 | 7e-18 | 0 | |

Terms kept by the default and its time against 11 fixed terms (C++ maps, per bend, default
settings of track; same ratios with TKT method 6 and 20 slices):

| bend, orbit `x = y` | particle | damap order 2 | damap order 4 | damap order 2, 2 knobs |
|---|---|---|---|---|
| LHC-like, `h = 3.6e-4`, `k1 = 1e-5`, `k2 = 1e-3`, 5 mm | 6 terms, 0.51 | 6, 0.52 | 8, 0.64 | 6, 0.49 |
| FCC-ee-like, `h = 1e-4`, `k1 = 1e-3`, 5 mm | 5 terms, 0.57 | 6, 0.48 | 8, 0.63 | 6, 0.48 |
| small ring, `h = 0.365`, `k1 = -0.11`, 2 cm | 9 terms, 0.81 | 10, 0.87 | 12, 1.19 | 10, 0.87 |

With the default and with 11 terms the coefficients of the maps are at the rounding level
(relative error per order below 1e-14 against 22 terms). With 3 terms the relative error of
the coefficients of order 1 and 2 is 3e-10 and 4e-7 (LHC-like), 7e-6 and 9e-4 (small ring).

A damap of order n at the reference orbit is complete with the terms up to n+1: for the
order 2 all the truncations above give the same map, for the order 4 the truncations at 3 and
4 change the coefficients of order 4 and 5 terms or more give the same map. The residual
difference between MADX-PTC and the default of MAD-NG is 4e-8 on the linear map around a
non-zero orbit (none at zero orbit).
Tests: `SBENDfhs` and `RBENDfhs` use `secnmul=3`, `testCurvedMultipoles` in `trackconv.mad`
(truncation alone: 7.4e-9 at 3, 3.5e-18 by default).

## 5. Thin multipole with an angle (thin bend)

MADX-PTC: `px' = px - B(x,y) + knl0*(1+delta) - knl0^2/lrad*x` with `1+delta =
sqrt(1+2pt/beta+pt^2)`, independent of the incoming `px`, `py` (measured: `px=0.1 ->
px'=0.1` exactly; `x=0.01 -> px'=-3.75e-5 = -knl0^2/lrad*x`; `pt=1e-3 ->
px'=2.1655e-4 = knl0*(sqrt(1+2pt/beta+pt^2)-1)`, `knl0=0.075`, `lrad=1.5`; the attribute
`angle` itself has no effect on the orbit). MAD-NG uses the `pz` of the full momentum, as
in the Hamiltonian of a curved element (`strex_kickhs`, selected by `angle != 0`). The
maps of `MULT` (`angle=0.075`) differ by 2.25e-3 on the linear map (`c11`, element on,
largest over the 64 configurations of the test against `seqxmult.txt`) and by 6.27e-5 on
the orbit (`c10`), MADX-PTC results at this angle only. MAD-NG applies the field kick
between two exact rotations of the frame by `angle/2` (`strex_kickhs`): at zero orbit,
against the formula of MADX-PTC above, `R21` differs by `-k1l (1/cos^2(angle/2) - 1) -
angle^4/(4 lrad) ~ -k1l angle^2/4` (`k1l=0.375`, `lrad=1.5`, proton 450 GeV, `knl0=angle`:
measured -3.298e-5, -1.322e-4, -5.334e-4, -2.206e-3 for `angle` = 0.01875, 0.0375, 0.075,
0.15, law -3.298e-5, -1.322e-4, -5.331e-4, -2.202e-3). A chain of `N` thin bends
converges to the exact sector bend as `1/N^2` (error on
the reference orbit 2.1e-4, 5.3e-5, 1.3e-5, 3.3e-6 for `N=1,2,4,8`). Tests: `MULT` and
`MULTs` are not compared, `testThinBendChain` and `testThinBendMap` in `trackconv.mad`.

## 6. Gradient in the wedge of a pole face (bends with `k1` and `e1`, `e2`)

Between a straight pole face rotated by `e` and the entry (exit) plane of the body, the
gradient gives, in the frame of the pole face, the kick `px += k1 (A x^2 - B y^2)`,
`py -= 2 k1 B x y`. PTC (`MAD8_WEDGE`, `wedge_coeff`), hence MADX-PTC, uses the small angle limit `A = B = e`,
and `A = 1.25 e`, `B = 0.75 e` with the multipole fringe. MAD-NG uses the hard edge limit
exact in `e`: `A = sin(e) cos(e)^2`, `B = sin(e)`, i.e. `k1 tan(e) (x^2 - y^2)`,
`-2 k1 tan(e) x y` in the frame of the body, and `A = sin(e) (cos(e)^2 + 1/4)`,
`B = 3/4 sin(e)` with the multipole fringe (which sees the reference `px = sin(e)`).

Checked by the integration of the Lorentz force through a soft edge `k1 x F(d/w)`, `d` the
distance to the pole face, field off the midplane from Maxwell, kick of order 2 for `w -> 0`
(`k1 = 1`, body frame, `w = 0.005`):

| e | px/x^2 | px/y^2 | py/xy | k1 tan(e) | k1 e (PTC, MADX-PTC) |
|---|---|---|---|---|---|
| 10 deg | 0.176323 | -0.176331 | -0.352654 | 0.176327 | 0.174533 |
| 30 deg | 0.577334 | -0.577365 | -1.154701 | 0.577350 | 0.523599 |
| 45 deg | 0.999958 | -1.000037 | -2.000003 | 1.000000 | 0.785398 |

The codes differ by O(e^3): `A` by `(7/6) e^3`, `B` by `e^3/6`, hence `2 k1 (7/6) e^3 x` per
edge on the linear map around an orbit `x`. `SBENDfhs` (`k1 = 0.25`, `e = 0.034, 0.030`)
differs from MADX-PTC by up to 2.4e-6 and `RBENDfhs` (`e = 0.072, 0.068`) by up to 2.6e-5 (`c22`,
orbit of 27 mm at the last edge with one slice); with the small angle limit they agreed to
5e-14. `TestTrackBack:testGradientWedge` checks the exact law on a bend of vanishing angle,
`testBendEdgeField` the bend against the integration through a soft edge.

## 7. Other observations

- The results of MADX-PTC differ between MAD-X 5.05.02 (references of 2019) and 5.08.01 for the
  kickers (up to 0.26 on `KICK`), `QUADfh` (1.6e-2) and the bends with `k1`, `k1s` and fringe
  (1.3e-3); the references of this directory were regenerated with 5.08.01 (CODATA 2018,
  `pmass=0.93827208816`). With the mass of CODATA 2014 the differences on the drifts are
  1.6e-7 instead of 3.6e-6 on `c56`: the old references were computed with another mass.
- Skew quadrupole strength `k1s` (maintainer's note): MADX-PTC treats `k1s` as a field error
  (`a2` component); a true skew quadrupole needs a tilt. MAD-NG combines `k1` and `k1s`
  into one `k1 = sqrt(k1^2+k1s^2)` and a tilt for the thick map (`quad_thicks`), in all
  cases, which is expected to be more accurate. The MAD-X conversion does the same
  combination only when the element has no other multipole component. Measured with MAD-X
  5.08.01 (`ptc_twiss`, TKT, method 2, 1 slice, no fringe, `x=3e-3 px=-2e-4 y=-2e-3
  py=3e-4`, quadrupole `l=1.5`, `k1=0.25`, `k1s=-0.2`):
  - alone: MADX-PTC gives exactly (difference 0.0) the result of a quadrupole with
    `k1=sqrt(0.25^2+0.2^2)` and `tilt=-0.5*atan2(k1s,k1)`, and differs by 9e-4 from the
    quadrupole without `k1s`; the final `px`, `py` of MADX-PTC and MAD-NG are identical to 12
    digits (`-5.697867154988e-04`, `-1.336470101890e-03`), which is why `QUADs` agrees to
    2e-14;
  - with a sextupole component `knl={0,0,0.01}`: MAD-NG changes the final `px` by 7.1e-9
    (the size of the sextupole kick) whereas MADX-PTC changes it by 6.5e-5 (`py`: 5.3e-5 against
    6.3e-8; MAD-NG raises the method of the element to 8 by default, 1.2e-8 and 6.0e-8 with
    the method 2 forced on the element), consistent with `k1s` being handled as a field error
    by the conversion when another multipole is present;
  - `ksl` on a quadrupole has no effect in MADX-PTC through MAD-X (result identical to the case
    without `ksl`), and changes the result in MAD-NG.
  For the bends, `k1s` is a thin multipole kick in both codes (`SBENDfhs`, `RBENDfhs` agreed
  to 5e-14 with the small angle wedge of section 6).

## 8. Equilibrium emittances with radiation: integration of the excitation

The equilibrium emittance of a mode is the excitation by the photons accumulated along the
ring divided by the damping of the one-turn map. The excitation is the integral of
`F = q |P_k A^-1 d|^2`, the variance `q` of the photon energies per unit length times the
invariant of the mode `k` given to the kick `d` of the energy. PTC adds the stochastic term
before and after each integration step (`radiate_2_probep`, `Sh_def_kind.f90:25081`, factor
`FAC*DS`), i.e. integrates `F` by the trapezoidal rule over each step, as MAD-NG did (agreement
2e-7 on the emittance with the same 10 steps). MAD-NG adds the end correction of
Euler-Maclaurin, `-+ l^2/12 F'` at the start and the end of each slice, with `F'` from the
equations of motion: the kick moves along the body as `A^-1 G d`, `G d = d(z')/dpt`. The
corrections of the inner slices cancel, the excitation becomes of fourth order in the slices.

Ring of `TestTwiss:testTwissEmit` (20 sbends of 2 m and 18 deg, positrons of 1 GeV, RF), error
of the horizontal emittance against the limit of many slices, 9.214355663e-07:

| slices per bend | 1 | 2 | 4 | 10 | 20 |
|---|---|---|---|---|---|
| trapezoidal rule (PTC, MAD-NG before) | 5.5e-2 | 1.4e-2 | 3.4e-3 | 5.5e-4 | 1.4e-4 |
| with the end correction (MAD-NG) | 8.4e-3 | 2.1e-3 | 5.2e-4 | 8.2e-5 | 2.0e-5 |

The excitation alone converges as the fourth power (-6.9e-4, -4.3e-5, -2.7e-6, -1.7e-7 for 1,
2, 4, 8 slices, FODO ring of 40 bends of 9 deg); the error left is the one of the damping of
the map (damping partition, second order in the slices), which is not corrected. The time of
twiss is unchanged (one more right-hand side in the linear system already solved at each kick).
Tests: `testTwissEmit`, `testTwissEmitSlices`, `testTwissBeamsize` in `twiss.mad`.

## Reproduction

`ptc_twiss` of one element with the MADX-PTC settings of `trackAllKind_macro.madx`:

```
beam, particle=proton, energy=1;
seqK: sequence, l=4;
  K1: hkicker, at=0.75, l=1e-3, kick=1.6667e-4;   ! b1 = 1/6
endsequence;
use, sequence=seqK;
ptc_create_universe;
ptc_create_layout, model=1, method=6, nst=1, time=true, exact=true;   ! model=2: TKT
ptc_setswitch, fringe=true, time=true, totalpath=false, exact_mis=true;
ptc_twiss, closed_orbit=false, no=1, icase=5, x=0.1, px=0, y=0, py=0, t=0, pt=0,
           betx=10, bety=10, betz=10, table=tw;
```

Add `kill_ent_fringe=true` or `kill_exi_fringe=true` to the element to test one edge only,
`fringe=false` in `ptc_setswitch` to remove all fringes.
