Round-trip regression tests for survey misalignment (`madl_geomap.mad` /
`madl_esurv.mad`): plain elements, assemblies, and the assembly
reference-frame passage (`sref`) mechanism.

A correct survey is a true involution: tracking forward from `$start` to
`$end`, then tracking backward from `$end` (using the forward end frame as
`X0`/`A0`) back to `$start`, must retrace the exact same frame at every
point, up to floating-point noise (~1e-15). Every test builds a sequence,
surveys it both ways, and checks the residual against a `1e-9` tolerance --
comfortably above numerical noise, but far below any real bug.

Run everything:

```
../../mad run_all.mad
```

or a single file directly, e.g.:

```
../../mad test_assembly.mad
```

Files:
- `common.mad` -- shared round-trip checker.
- `test_elements.mad` -- drift, sbend, thin multipole kick, true rbend (all
  e1/e2 combinations), a sub-element chain, and changedir; all 6
  misalignment quantities individually and combined, crossed with tilt and
  element direction.
- `test_assembly.mad` -- assemblies with a straight or curved body,
  downstream (forward) invariance, and two assemblies in sequence in both
  directions (regression test for a cross-assembly snapshot contamination
  bug).
- `test_assembly_sref.mad` -- the `sref`/changeref passage used when one
  assembly hosts several independent beam lines (e.g. a shared LHC
  cryostat), each laterally offset from the assembly's own misalignment
  reference frame.
