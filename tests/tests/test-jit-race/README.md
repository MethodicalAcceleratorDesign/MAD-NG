# LuaJIT trace race (2026-11-13)

b10.mad: L=lhc T=track M=2 AMP=1e-6 RF=0, instructions via /usr/bin/time -l.
Method: the same binary copied in directories of different path lengths, b10.mad run alone or with w2.mad.
w.mad/w2.mad/w3.mad: light jit.attach observers (traces per site, aborts, root link types, hot counter slots).
Finding: hot counter slot = (pc>>2)&63 depends on proto addresses (heap layout, path strings); if convert_name
(madl_madx) is not compiled first, it is inlined with gsub stitches in __index/__newindex roots and in ~800
side traces at madl_object.mad:179 (+4-5e9). Fixed by 8a99dc59 (warm-up, cvnames reverted). Remaining spread
22.5-25.2e9 over 8 locations: other races, unknown.
