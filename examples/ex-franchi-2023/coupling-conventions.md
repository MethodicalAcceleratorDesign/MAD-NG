# Off-momentum conventions of the linear coupling extractor

This concerns `gphys.optfun(A,'f1001...')` / `'f1010...'` in `nf_cplg`.
It does not concern the construction of `gnf` / `ham` by `nf:analyse()`.

The correction `17c3c97d` retains the Edwards-Teng factor `1/kpa`. Its only
change is to omit `dpp1` from the betas used internally to normalize the canonical
coupling matrix. The public geometric-slope `betx` / `bety` are unchanged.

## Coordinates and the published transformations

Let `p=P/P0=sqrt(1+2*pt/beta0+pt^2)`. In MAD-NG, at zero transverse momentum,
`xprime=px/p`: this is checked by tracking a unit drift with the public API.

Lebedev-Bogacz Eq. (1.3) uses canonical momenta that equal the slopes outside a
longitudinal magnetic field. These differ from MAD-NG's normalization to `P0`.
See [Lebedev and Bogacz, sections 1 and 6](https://arxiv.org/pdf/1207.5526).

For each transverse plane define `D=diag(sqrt(p),1/sqrt(p))`. A symplectically
normalized map in slope coordinates is obtained from the MAD-NG normalizer by
left multiplication by `diag(D,D)`, with the common mode-amplitude scaling
absorbed in the normal coordinates. The relevant quantities transform as

```
beta_slope  = p * beta_canonical
alpha_slope = alpha_canonical
R_slope     = D * R_canonical * D^-1
R12_slope   = p * R12_canonical
R21_slope   = R21_canonical / p
```

The Calaga-Tomas-Franchi extraction uses the normalized coupling matrix
`Gx * (C/gamma) * Gy^-1`; the code represents `C/gamma` by the symplectic
conjugate of `R`. Here

```
G(beta,alpha) = [[1/sqrt(beta), 0], [alpha/sqrt(beta), sqrt(beta)]]
G_slope * D  = G_canonical
```

Consequently the normalized matrix, and hence both linear coupling RDTs, are
unchanged by this conversion when both `R` and the betas are transformed.
See [Calaga, Tomas and Franchi, Eq. (5), (9), (10)](https://journals.aps.org/prab/pdf/10.1103/PhysRevSTAB.8.034001).

Before `17c3c97d`, `nf_cplg` used the canonical `R` with the slope betas. It
therefore implemented only one half of this coordinate conversion. The correction
uses canonical quantities throughout the internal normalized coupling matrix.
An alternative would transform `R` to slopes internally; the above identity
shows the equivalence. The reported `R` convention is kept unchanged.

At `pt=0`, `p=1`, so this correction has no effect. It also preserves the distinction
between the Edwards-Teng betas and the projected `beta11` / `beta22`:

```
before: sqrt(beta11 * p / kpa)
after:  sqrt(beta11     / kpa)
```

## Public-API controls in `conventions.mad`

1. Obtain a coupled normalizing `A` from `twiss`. Compare extraction at a shifted
   momentum with extraction from the converted normalizer in slope coordinates.
   Check both betas and both off-diagonal `R` transformations. The unit-drift
   test independently checks the momentum convention used by `track`.
2. Use the full fourth-order TPSA `A` returned by `twiss`, with dispersion,
   normal/skew sextupoles and a skew-strength knob. Apply the published 2x2
   normalized-matrix formulas directly to `optfun`'s functional betas, alphas,
   `kpa` and `R`, after converting all of them to slopes. Compare with the
   canonical `optfun` RDTs, including their momentum and mixed momentum-knob
   coefficients. No independent Twiss or coupling solver is used here.

With `p=1.1`, the first control on `f1001` gives an absolute discrepancy
`1.0919670196e-4` before the correction and `6.13e-19` afterwards. The slope
reference itself agrees with the nominal normalized RDT to rounding precision.
The functional test gives the following discrepancies of the raw `pt` coefficients:

| Function | Before | After |
|---|---|---|
| `f1001` | `0.0013858382 + 0.0011621097 i` | `0` |
| `f1010` | `0.0003445962 + 0.0000871853 i` | `0` |

The mixed momentum-knob discrepancy also drops from order one to rounding
precision. All functional coefficients are additionally compared with a relative
norm, accounting for the large higher derivatives of the small synthetic ring.
These are coordinate-consistency controls, not a claim that a real lattice's
normalizer stays fixed when its momentum changes.
