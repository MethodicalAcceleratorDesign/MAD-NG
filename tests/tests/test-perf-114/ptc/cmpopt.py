import sys, shlex
def tfs(p):
    cols, rows = None, []
    for l in open(p):
        if l.startswith('*'): cols = l.split()[1:]; continue
        if l.startswith(('@','$')) or not l.strip(): continue
        t = shlex.split(l); rows.append(dict(zip(cols, t)))
    return rows
ng, pt = tfs(sys.argv[1]), tfs(sys.argv[2])
key = lambda n: n.upper().split(':')[0]
j, m, skipped = 0, [], 0
for r in ng:
    n = key(r['name'])
    k = j
    while k < len(pt) and key(pt[k]['NAME']) != n: k += 1
    if k == len(pt): skipped += 1; continue
    m.append((r, pt[k])); j = k+1
def f(x): return float(x)
ds  = max(abs(f(a['s'])-f(b['S'])) for a,b in m)
db1 = max((abs(f(a['beta11'])/f(b['BETA11'])-1), key(a['name'])) for a,b in m)
db2 = max((abs(f(a['beta22'])/f(b['BETA22'])-1), key(a['name'])) for a,b in m)
dd  = max((abs(f(a['dx'])-f(b['DISP1'])), key(a['name'])) for a,b in m)
dm1 = max(abs(f(a['mu1'])-f(b['MU1'])) for a,b in m)
dm2 = max(abs(f(a['mu2'])-f(b['MU2'])) for a,b in m)
bmax = max(f(b['BETA11']) for a,b in m), max(f(b['BETA22']) for a,b in m)
dmax = max(abs(f(b['DISP1'])) for a,b in m)
print("matched %d (NG rows %d, PTC rows %d, NG unmatched %d)" % (len(m), len(ng), len(pt), skipped))
print("max|ds|=%.2e m  max rel dbeta11=%.2e (%s)  dbeta22=%.2e (%s)" % (ds, db1[0], db1[1], db2[0], db2[1]))
print("max|dD|=%.2e m (%s) [max|D| %.3f m]  max|dmu1|=%.2e  max|dmu2|=%.2e  [beta max %.0f, %.0f m]" % (dd[0], dd[1], dmax, dm1, dm2, bmax[0], bmax[1]))
