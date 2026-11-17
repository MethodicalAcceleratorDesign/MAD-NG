#!/usr/bin/env python3
# median (min-max) per case and binary from r7.txt, results (q, dq, lost...) checked per binary
import re, sys, statistics as st
T, Rz = {}, {}
for l in open(sys.argv[1]):
  if l.startswith('LOAD'): print(l.strip()); continue
  f = l.split(None, 2)
  if len(f) < 3: continue
  case, b, rest = f
  m = re.search(r'time=([0-9.]+)', rest)
  if not m: T.setdefault((case, b), []).append(None); Rz.setdefault((case, b), set()).add('ERR '+rest.strip()[:80]); continue
  T.setdefault((case, b), []).append(float(m.group(1)))
  Rz.setdefault((case, b), set()).add(re.sub(r' time=.*', '', rest.split(' ', 3)[-1]).strip())
cases = sorted({c for c, _ in T}, key=lambda c: list(dict.fromkeys(c for c, _ in T)).index(c))
print("%-18s %-22s %-22s %-22s %8s %8s" % ("case", "1.1.14 m4", "base m2", "1.2 m2", "1.2/114", "1.2/base"))
for c in cases:
  row, med = [], {}
  for b in ('v114', 'base', 'v12'):
    v = [x for x in T.get((c, b), []) if x is not None]
    if v: med[b] = st.median(v); row.append("%.3f (%.3f-%.3f)" % (med[b], min(v), max(v)))
    else: row.append("n/a")
  r1 = "%+.0f%%" % (100*(med['v12']/med['v114']-1)) if 'v12' in med and 'v114' in med else "n/a"
  r2 = "%+.0f%%" % (100*(med['v12']/med['base']-1)) if 'v12' in med and 'base' in med else "n/a"
  print("%-18s %-22s %-22s %-22s %8s %8s" % (c, row[0], row[1], row[2], r1, r2))
print()
for c in cases:
  for b in ('v114', 'base', 'v12'):
    print("%-18s %-5s %s" % (c, b, ' | '.join(sorted(Rz.get((c, b), {'-'})))))
