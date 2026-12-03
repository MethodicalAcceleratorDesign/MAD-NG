MAD-NG
===

**Methodical Accelerator Design, Next Generation**

[![DOI](https://zenodo.org/badge/37848936.svg)](https://zenodo.org/doi/10.5281/zenodo.7428893)
[![License: GPL v3](https://img.shields.io/badge/license-GPL%20v3-blue.svg)](COPYING)

**[Website](https://methodicalacceleratordesign.github.io/MAD-NG/) &middot;
[Download](https://cern.ch/mad/releases/madng/last/) &middot;
[Manual](https://cern.ch/mad/releases/madng/html/) &middot;
[Examples](examples) &middot;
[Issues](https://github.com/MethodicalAcceleratorDesign/MAD-NG/issues)**

MAD-NG is the next-generation successor of MAD-X: a standalone application for the design, modeling and optimization of particle accelerators, and for beam dynamics and optics studies.

- **Optics and design**: survey, closed orbit, twiss, matching, orbit correction, emittances, tapering and aperture, for rings and lines.
- **Symplectic tracking**: particles and maps tracked through thick elements, with misalignments, field errors, fringe fields and radiation.
- **High-order maps**: truncated power series (GTPSA) of the phase space variables, and normal forms for tunes, chromaticities, anharmonicities and resonance driving terms.
- **Parametric maps**: the maps, the normal forms and the optical functions also depend on knobs, e.g. the strengths of the magnets or their misalignments, as polynomials up to the chosen order.
- **Sensitivity maps**: the derivatives of the maps, the optics and the resonance driving terms with respect to the knobs, by differential algebra without finite differences, also around zero, e.g. elements switched off or aligned: the elements sensitive to misalignments, e.g. inducing a tune shift, are found without misaligning them.
- **Scripting**: Lua with a few extensions and the LuaJIT compiler. MAD-X lattices load in the MADX environment, and [PyMAD-NG](https://pymadng.readthedocs.io/en/latest/) drives MAD-NG from Python.

Installation
---

Download the file for your platform from the [latest release](https://cern.ch/mad/releases/madng/last/), rename it and make it executable:

```sh
mv mad-linux-* mad     # or mad-macos-*
chmod u+x mad
./mad                  # interactive mode
./mad script.mad       # batch mode
```

On macOS, MAD-NG 1.2 requires Apple silicon and macOS 15.0 or above; an Intel binary is available on request. To build MAD-NG from the sources, see the [manual](https://cern.ch/mad/releases/madng/html/mad_gen_intro.html#installation).

Example
---

A cell matched to 90 degrees of phase advance in both planes, and its optics:

```lua
local beam, sequence, twiss, match in MAD
local quadrupole, sbend in MAD.element

local v  = { kf=0.29, kd=-0.29 }  -- knobs

local qf = quadrupole 'qf' { l=0.5, k1 := v.kf }  -- deferred expressions
local qd = quadrupole 'qd' { l=0.5, k1 := v.kd }
local mb = sbend      'mb' { l=2, angle=math.pi/16 }

local cell = sequence 'cell' { l=10, refer='entry',
  qf { at=0 }, mb 'b1' { at=1 }, qd { at=5 }, mb 'b2' { at=6 },
  beam = beam { particle='positron', energy=1 },
}

match {  -- 90 degrees per cell
  command   := twiss { sequence=cell, observe=1 },
  variables  = { { var='v.kf' }, { var='v.kd' } },
  equalities = { { expr=\t -> t.q1-0.25 }, { expr=\t -> t.q2-0.25 } },
}

local t = twiss { sequence=cell } :write'cell_tw.tfs'
print(v.kf, v.kd)      -- 0.54656  -0.57836
print(t.q1, t.q2)      -- 0.25  0.25
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/optics-dark.svg">
  <img src="docs/optics-light.svg" alt="Beta functions and dispersion of the matched cell" width="560">
</picture>

The sensitivity of the tunes and of the chromaticities of this cell to the horizontal misalignments of its magnets, once sextupoles are added to correct the chromaticities. The elements remain aligned, their misalignments are the knobs of the map:

```lua
local damap in MAD
local sextupole in MAD.element
local printf in MAD.utility

v.sf, v.sd = 0, 0
local sf = sextupole 'sf' { l=0.2, k2 := v.sf }
local sd = sextupole 'sd' { l=0.2, k2 := v.sd }

cell:install { sf { at=0.6 }, sd { at=5.6 } }

match {  -- chromaticities set to zero
  command   := twiss { sequence=cell, observe=1 },
  variables  = { { var='v.sf' }, { var='v.sd' } },
  equalities = { { expr=\t -> t.dq1 }, { expr=\t -> t.dq2 } },
}

local elms = { qf, qd, sf, sd }
-- mo=3: the knobs move the closed orbit, which feeds order 3 down to dq1, dq2
-- to=3: total order of the variables and the knobs
local X0   = damap { nv=6, mo=3, np=4, po=1, to=3, pn={'qf','qd','sf','sd'} }
for _,e in ipairs(elms) do e.misalign = { dx=X0[e.name] } end  -- knobs, all zero

local opt = {  -- derivatives of beta11, beta22 along the cell
  'beta11_1000', 'beta11_0100', 'beta11_0010', 'beta11_0001',
  'beta22_1000', 'beta22_0100', 'beta22_0010', 'beta22_0001',
}
local t  = twiss { sequence=cell, X0=X0, misalign=true, saveanf=true, trkopt=opt }
local nf = t.__nf[1]  -- normal form of the parametric map

for i,e in ipairs(elms) do  -- derivatives with respect to dx [1/m]
  printf("%s %7.4f %7.4f %8.4f %8.4f\n", e.name,
         nf:q1{1,i}, nf:q2{1,i}, nf:dq1{1,i}, nf:dq2{1,i})
end
--    ∂q1/∂dx ∂q2/∂dx ∂dq1/∂dx ∂dq2/∂dx
-- qf  0.2385  0.3477  -0.1995  -0.5223
-- qd -0.1811 -0.1298   0.1738   0.1822
-- sf -0.1353  0.0315   0.3198   0.3154
-- sd  0.0609 -0.2670  -0.2733   0.0501
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/sensitivity-dark.svg">
  <img src="docs/sensitivity-light.svg" alt="Beta beating along the cell for a horizontal misalignment of 1 mm of each magnet" width="560">
</picture>

The beta beating along the cell for a misalignment of 1 mm of each magnet, i.e. the derivatives (columns `beta11_1000`, ... of `t`) divided by the beta functions, drawn here with 10 slices per element. A displaced quadrupole moves the closed orbit in the sextupoles, which focus the beam off axis. The chromaticities are with respect to pt.

Documentation
---

- [Reference manual](https://cern.ch/mad/releases/madng/html/) &ndash; [PDF](https://cern.ch/mad/releases/madng/pdf)
- [Guide: design of a small ring](https://cern.ch/mad/releases/madng/html/mad_gen_guide.html)
- [Coming from MAD-X](https://cern.ch/mad/releases/madng/html/mad_gen_madx.html) &ndash; [Differences with MAD-X and PTC](https://cern.ch/mad/releases/madng/html/mad_phy_differences.html)
- [All releases](https://cern.ch/mad/releases/madng/) &ndash; [Logs](https://cern.ch/mad/releases/madng/logs)

Cheatsheets
---

- [MATLAB, Python, Julia, and MAD-NG comparison](https://methodicalacceleratordesign.github.io/MAD-NG/madng-comparison-cheatsheet.html)
- [MAD-NG Language](https://methodicalacceleratordesign.github.io/MAD-NG/madng-cheatsheet.html)

Publications and Presentations
---

- [ATS Seminar 2025](https://indico.cern.ch/event/1615996/)
- [ICAP 2024 Paper](https://arxiv.org/abs/2412.16006)
- [ICAP 2024 Presentation](https://indico.gsi.de/event/19249/contributions/82657/)
- [HB 2023 Paper (pre-v1.0)](https://proceedings.jacow.org/hb2023/papers/thbp15.pdf)

To cite MAD-NG, use the DOI [10.5281/zenodo.7428893](https://doi.org/10.5281/zenodo.7428893).

License
---

MAD-NG is free software distributed under the [GNU General Public License v3](COPYING).
