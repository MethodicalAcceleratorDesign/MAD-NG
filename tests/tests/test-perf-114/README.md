# Reference Q, dQ and speed vs release 1.1.14 (2026-11-11/12)

Lattices (copy them next to the scripts before running):
- LHC B1 6.8 TeV: `examples/ex-lhc/lhcb1.seq`, `examples/ex-lhc/lhc_var0.mad` (undefined vars = 0, no RF)
- LCC 92a107 z: `examples/ex-fcc_ee-lcc/LCC92a107_z.seq`, positron 45.6 GeV, cs_frac=cs_comp=dogleg_on=0, sxt_on=1, rf_on 0/1
- FCC-ee ttbar: `tests/tests/test-fccee-synrad/fccee_t.seq` (untracked), positron pc=182.5, cycle SP.8, lagca1=lagca2=0.5, RF off by voltca1=voltca2=0 (= nocavity=true)

Same optics PTC vs MAD-NG (ptc/cmpopt.py ng.tfs ptc.tfs, *_opt.madx): LHC and ttbar identical
(dbeta/beta <= 3e-5, |dmu| <= 3e-6); LCC identical ONLY with `sequence('fccee_p_ring', {line, rbarc=true})`:
LCC is made of MAD-X LINEs, so the MAD-X rbarc (rbend L chord -> arc) is not applied by MADX:load.

Reference values (MAD-NG chroma quad converged m2..m8, nslice 1..4; PTC method 6 nst 10 exact):

| case     | Q1             | Q2             | dQ1      | dQ2       | q3          |
|----------|----------------|----------------|----------|-----------|-------------|
| LHC 5D   | 62.3099999991  | 60.3200000015  | 0        | 0         |             |
| LCC 5D   | 198.2000031800 | 174.3000586012 | 0.221019 | 0.341380  |             |
| ttbar 5D | 398.1500001944 | 398.2200001616 | 0.032376 | -0.025422 |             |
| LCC 6D   | 198.2000031800 | 174.3000586012 | 0.221019 | 0.341380  | 0.04950925  |
| ttbar 6D | 398.1500001944 | 398.2200001615 | 0.032376 | -0.025422 | 0.12945361  |

PTC agrees to 1e-6 on dQ, 1e-8 on Q (except ttbar Q2 drifting with nst in PTC), QS = q3 to 1e-8.
1.1.14 m4 (no chroma in the quad): dQ wrong (LHC -0.021, LCC dQ2 0.169, ttbar -0.009/-0.318 = 1.3e-4 of the
natural chroma -554/-2261), q3 ttbar 0.1318 wrong.
6D dq (29584d80) = dq of the one-turn map without cavities (RF off, Bmad chrom_calc), 0 with radiation.

Speed (ng/run6.sh, 5 interleaved runs, median s; HEAD 85006215 dev build chroma m2 vs release 1.1.14 m4):
twiss LHC 0.687/1.126, LCC 5D 1.070/1.399, LCC 6D 2.026/2.665, ttbar 5D 1.180/1.667, ttbar 6D 1.466/1.936 (29584d80, 6D dq: twiss 6D ttbar 1.564 -> 1.697 s, LCC 2.222 -> 2.352 s),
track (100 particles, 2 turns, AMP=1e-6) LHC 0.567/0.780, ttbar 6D 0.717/1.010.

Scripts: ng/b8.mad (Q, dQ, optics table: env L, RF, M, NS, RBARC, OUT), ng/b10.mad (timing twiss/track, AMP),
ng/b11.mad (cofind/track/twiss breakdown), ng/b14.mad (4D sd4 order 1 vs 2), ng/b15.mad (twiss 6D with a knob),
ng/kbqm.mad (200 contiguous quads, us/quad: env M, MO, NP), ptc/*.madx (references; *_n10 nst=10, *_q3 summary table).
Paths in ng/run6.sh are those of the session scratch directory.
