# 6D chromaticity work (2026-11-10/12)

- `proto_dq6d_gphys.patch`: prototype in `madl_gphys.mad` (normal): keeps the raw order-2 coefficients killed by the
  6D normal form in `nf.v2` (x.h3+-, y.h3+-). Removed from the working tree on 2026-11-11 (unused, unvalidated).
- `dq6.mad`, `dq6c.mad`, `dq6n.mad`: computation of dq1/dq2 from `nf.v2` (dq1 = -Im(v(100010) dh3+/dpt + v(100001) dh3-/dpt)/2pi).
- `taper/`: FCC-ee ttbar studies (fccee_t.seq, SP.8 = middle of RF, lag 0.5, no radiation): RF/taper (dqtaper, dq6rf),
  5D chroma (dq5d, nf vs forward difference), sextupole method-2 error (sxerr), weak-bend symplecticity (bend*, symp*).
- Results and conclusions: see the session notes (memory project_dq6d) — prototype not invariant along the ring at
  nominal RF; 5D limit (low voltage) matched the 5D dq.
