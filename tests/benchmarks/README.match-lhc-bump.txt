LHC B2: phase-bump preparation and nonlinear matching, 2026-11-22
================================================================

Scope and result
----------------
Same frozen production executable, same 32 knobs/16 constraints, weights, bounds,
method 4 and solver options. Only initial B2 preparation changes; each case computes
its own tune/detuning reference afterwards. Thus these are different study working
points, NOT a solver speedup on exactly the same objective.

Preparation                  RDT calls    CPU seconds    FMIN/all constraints
Original B1                  31           1147.0         yes
Original B2                  59           2198.0         yes
B2 A81 F correction factor1   39           1550.1         yes
B2 explicitly closed bump    16            639.7         yes
The last case also uses3 linear TPSA tune-closure evaluations (0.8sCPU in this run).
These use order 1/two knobs; RDT evaluations use order 4/32 knobs and two IP tracks.
The nonlinear reference evaluation before match is outside the counters in all cases.
CPU comparisons depend on JIT/load; the call counts are the primary observation.
Closed-bump result F=4.56286, zero violated constraints, native statusFMIN.
Native full nonlinear run:16 = 1 initial + 9 principal trials + 6 line probes.

Why examine the initial setting?
--------------------------------
The same -2*a2 correction is applied to kqtf_a81b1 and kqtf_a81b2; B1 has 4 active
trims in this family and B2 has 8. The original MAD-X input explicitly marks four
B1 devices MQT_UNPLUGGED. This coefficient also appears in the historical MAD-X
example. It is a preparation issue to examine, not an established recent reverse
regression. Counting magnets does not determine the exact beta-weighted correction.

B2 tunes before phase change:62.2750522430/60.2950474188.
After original trim phase change:62.2711516436/60.2972575362.
Closure adjusts only A81F/D through existing match/track/normal APIs and the supplied
TPSA Jacobian. It recovers the pre-phase tunes to~3e-13 while changing IP1/IP5 phases
by less than3e-6turn. No new optimizer option or solver code; the preparation uses an ordinary two-tune matching command.

Integration on the recent source snapshot
-----------------------------------------
The original example now closes B2 automatically before its RDT reference.
Both beams completed on a private binary from58cef7f9:
B1:31calls,FMIN,F=15.4293,1275.1sCPU; B2:16calls,FMIN,F=4.56286,693.9sCPU.
Closure:3linear calls,0.8sCPU. All final constraints satisfied; B1 keeps its
reference trajectory. See matching-lhc-integrated-results.json for the native
trajectories, source/binary hashes and scope.

Reproduce
---------
Work in a PRIVATE copy of examples/ex-lhc-f2002 containing the original lattice
and data files. Use a separate executable: no rebuild or owner file modification.
Let bench be the absolute path of this benchmark directory, source the original
ex-lhc-f2002.mad, and private_mad the frozen/private executable.

  "$private_mad" "$bench/match-lhc-closed-bump.mad" "$source" --output review-b2-closed-bump.mad
  "$private_mad" "$bench/match-lhc-cycle-invariants.mad" review-b2-closed-bump.mad

The generator accepts the two-beam example and changes the beam loop and main
maxcall budget to100. It adds closure only for legacy unclosed versions. No wall timeout. It captures the pre-phase tunes using
a scalar Twiss and performs a two-knob,order 1 TPSA match before the original RDT
reference. It also checks the closed tunes and prints IP5 phases. The test hook leaves
the two-knob match alone and compares normal-form invariants and all32 derivatives
betweenIP1/IP5 in the RDT match. Maximum normalized discrepancy4.08249e-10.

Limits and handoff
------------------
The original example integration uses only existing APIs; no optimizer or tracking
formula is changed. The historical factor2 is retained in the phase setup, then
the explicit two-tune closure corrects the bump according to its intended targets.
This does not establish that the old factor was unintended or a universal solver
improvement. The earlier diagnostic records remain as measured.
See matching-lhc-bump-results.json for call trajectories, closure output, summaries,
hashes and scope. Earlier direction tests are in README.match-sign-basin.txt.
Raw scripts/logs and the frozen executable remain under the private workspace
work/release-review-1.2-2026-11-21. No job is left running after this validation.
