# Optics, RDTs and normal form with radiation (2026-11-13)

Scripts run with `src/mad` in a directory holding `fccee_t.seq`/`fccee_t.mad` (tests/tests/test-fccee-synrad).
Case ttbar: positron pc=182.5, cycle SP.8, lags 0.29938310152724/0.33415233780977, one taper, radiate=true.

Commits: 44833f6c (map2bet per mode normalization), af2aa6ea (normal: damped denominators from diag r1i),
f551c50c (nfana per mode normalization of A: RDTs), 398f27cd (ham of damped maps per component).

- bratio.mad, bratio2.mad: beta rad/bare, beta*gama-alfa^2 (was 1 -> 0.897 over a turn).
- cpl.mad: PTC canonize_damping (rows) singular at full coupling (tilt pi/4): kept the column form.
- rdtper.mad, rdtper2.mad (NORAD=1): RDT periodicity end/start (now 1.000000 with radiation).
- aend.mad: normalized end A vs A0 per order; N = A0^-1 M A0 order 2 (was 6.3e-2 with radiation).
- hamchk.mad (D=0|1e-3): order-3 ham vs field of the linearly normalized map.
- bsper.mad: beam sizes periodic with radiation (bsiz correct by design: damped A + excitation since start).
- sigchk.mad: sigx^2 vs ex*beta11+(dx*sigpt)^2: [-2.4e-5, 1.4e-3] normalized beta, up to 5.6e-2 raw beta.
- qscan.mad (bare), qscanr.mad (rad): chrom "6D"-"56D" gap vs fractional q1 (no pole at q1=q3, 2q3).
- k2scan.mad (CASE=bare|rad): gap linear in sextupole scale; fdown.mad perturbative decomposition
  (bare closes: sext part 0.724/2.954 = exact; rad does not close, open).
Open: f220000 (non-resonant RDTs) not periodic even without radiation; rad chroma gap decomposition.
- kern.mad: non-resonant RDTs (f220000, f111100, f002200) at end of turn = kernel (detuning) generator of the
  one-turn normal form to 10 digits: nfana removes only the linear phase (PTC extract_a2 also removes the kernel).
- escan.mad (PC=...): gap "6D"-"56D" vs energy, lag matched for pt0=0 at SP.8 (escan.log): gap ~ (E/182.5)^3,
  i.e. ~ U0/E (radiation), 56D = bare chroma at all energies.
- rdt5.mad (MD=4|5, RAD=1): order 5 RDT periodicity; kernel removal (1bb337a9): f410000/f320000 were x19.5/x4.3.
- rdtcost.mad: LHC trkrdt mapdef=4 13355 rows: 34.9 s before, 42.9 s with BCH (103.5 s with compose+logpb), A/B same load: Lua BCH 42.37 s, C bchpb 41.76 s (best of 2x2).
