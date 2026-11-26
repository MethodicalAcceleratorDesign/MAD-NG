# ex-rk-edge: validate an edge model of MAD-NG from Maxwell and the Lorentz force

MAD-NG validates its own hard-edge models without any other code: `MAD.rkint.integrate`
integrates the equations of motion in a field built from first principles, with a damap as state,
and gives the map to the order of the damap (no finite differences). The hard-edge model is the
limit of a soft edge of width `w -> 0`, so the residual of each order of the map against the
native element must vanish with `w` at a definite rate.

Run from this directory:

```
../../src/mad ex-rk-edge.mad     # both scripts, about 16 s
../../src/mad wedge-law.mad      # about 5 s
../../src/mad bend-edge.mad      # about 12 s
```

## Files

- `wedge-law.mad`: the law alone, straight frame, no dipole. Gradient `By(x,0,s) = k x F(d/w)`,
  `F = (1+tanh)/2`, `d = s cos(e) - x sin(e)` the distance to a pole face rotated by `e`; map of
  order 2 from `-L` to `L` against drift, wedge kick `px += k c (x^2-y^2)`, `py -= 2 k c x y`,
  quadrupole of MAD-NG, for `c = tan(e)` (exact) and `c = e` (small-angle limit of MAD8 and PTC).
- `bend-edge.mad`: the real element. Entry of an sbend with `angle`, `k1`, `e1` and
  `fint = w/(4 hgap)` (the integral of `F(1-F)/(2 hgap)`) against the Runge-Kutta map through
  `(b + k x) F(d/w)`, straight frame before the entry, curved frame (`h = b`) after; maps of the
  C++ (fringe bend+mult) and Lua (fringe bend) engines.
- `ex-rk-edge.mad`: runs both.

## How the field and the motion are built

- Field from the midplane only, scalar potential `psi = y b0 - y^3/6 D b0 + ...`,
  `D = dxx + h/hs dx + dss/hs^2` (Laplacian in the Frenet-Serret frame, `hs = 1 + h x`, `h = 0` in
  the straight frame), `By = dy psi`, `Bx = dx psi`, `Bs = ds psi/hs`:
  `By = b0 - y^2/2 D b0`, `Bx = y dx b0`, `Bs = y ds b0/hs` are enough for maps of order 2; order 3
  needs the `y^3` terms of `Bx` and `Bs`, order 4 the `y^4` term of `By` (next term of `psi`).
- Lorentz force with `s` as independent variable, tracking coordinates of MAD-NG:
  `x' = hs px/pz`, `px' = h pz + hs (y' Bs - By)`, `y' = hs py/pz`, `py' = hs (Bx - x' Bs)`,
  `t' = 1/beta - hs (1/beta+pt)/pz`, `pt' = 0`, with `x' = px/pz`, `y' = py/pz` in the brackets.
- `rhs(s, z)` returns `z:same()` filled with the six derivatives; `z` is a damap, so the
  Runge-Kutta (order 8) carries the whole map. The step follows the edge: `nstep = 40 l/w`.

## Results (src/mad of 2026-11-26), maximum residual of the coefficients, order 1 / order 2

`wedge-law.mad`, `k = 1`, `w = 0.020, 0.010, 0.005`:

| e | `k tan(e)` | `k e` |
|---|---|---|
| 10 deg | 1.70e-4 / 1.72e-4, 4.26e-5 / 4.30e-5, 1.06e-5 / 1.07e-5 | order 2: 3.6e-3 constant |
| 30 deg | 2.20e-4 / 5.08e-4, 5.51e-5 / 1.27e-4, 1.38e-5 / 3.18e-5 | order 2: 1.08e-1 constant |
| 45 deg | 3.27e-4 / 3.42e-3, 8.26e-5 / 3.31e-4, 2.07e-5 / 8.27e-5 | order 2: 4.3e-1 constant |

With `tan(e)` both orders vanish as `w^2`; with the small angle the order 2 keeps
`2 k (tan(e) - e)` (3.6e-3, 1.08e-1, 4.29e-1), the error of that model.

`bend-edge.mad`, `b = 1/2.737`, `hgap = 0.035`, `w = 0.020, 0.010` (C++ and Lua identical):

| k1 | e | order 1 | order 2 |
|---|---|---|---|
| -0.11 | 30 deg | 2.64e-4, 6.64e-5 | 1.413e-3, 7.099e-4 |
| -0.11 | 45 deg | 4.34e-4, 1.10e-4 | 2.937e-3, 1.482e-3 |
| -0.11 | 0 | 1.71e-4, 4.28e-5 | 7.970e-4, 3.984e-4 |
| 0 | 30 deg | 2.60e-4, 6.54e-5 | 1.122e-3, 2.822e-4 |

Order 1 vanishes as `w^2`; order 2 as `w` with `k1` (finite extent of the fringe of the gradient,
also at `e = 0`) and as `w^2` without.

## Variants

Other profiles `F` (Enge), the exit edge (mirror `s -> -s`), `e2`, rbend, order 3 (fringe of the
quadrupole, `fringe=mult`, the `y^3` terms of the field), `k1s`, or a measured field map in place
of `b0`.
