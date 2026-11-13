#!/usr/bin/env python3
# usage: help_examples.py <dump> <mad> <workdir> ; dump from: mad -e "help('**', 'dump.txt')"
# run the EXAMPLES of the help pages, compare the printed lines with the expected outputs in comments
# (DIFF can be a comment that describes instead of giving the output)
import re, subprocess, sys, os
dump, mad, wd = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
txt = open(dump).read()
secs = re.split(r"\n(\d+(?:\.\d+)*) ([^\n]+)\n[=-]+\n", txt)
res = []
for i in range(1, len(secs), 3):
    num, name, body = secs[i], secs[i+1], secs[i+2]
    m = re.search(r"\nEXAMPLES\n(.*?)(?:\n[A-Z][A-Z ]+\n|\Z)", "\n"+body, re.S)
    if not m: continue
    code = "\n".join(l[2:] if l.startswith("  ") else l for l in m.group(1).split("\n"))
    if not re.search(r"\S", code) or code.lstrip().startswith("--"): continue
    lines = code.split("\n"); exp = []
    for j,l in enumerate(lines):
        if re.search(r"\b(printf|print|io\.write)\s*[\(\"']", l):
            c = re.search(r"--\s*(.*)$", l)
            if c and not re.search(r"[\"'].*--.*[\"']", l): exp.append(c.group(1).strip())
            elif j+1 < len(lines) and re.match(r"\s*--\s*(.*)$", lines[j+1]) and not re.search(r"\b(printf|print)\b", lines[j+1]):
                exp.append(re.match(r"\s*--\s*(.*)$", lines[j+1]).group(1).strip())
            else: exp.append(None)
    f = os.path.join(wd, "ex_%s.mad" % num.replace(".","_")); open(f,"w").write(code+"\n")
    try:
        p = subprocess.run([mad, "-q", f], cwd=wd, capture_output=True, text=True, timeout=300)
        out, err, rc = p.stdout, p.stderr, p.returncode
    except subprocess.TimeoutExpired:
        res.append((num, name, "TIMEOUT", [])); continue
    status = "OK"
    if rc != 0 or "traceback" in err.lower() or "traceback" in out.lower(): status = "ERROR"
    elif "warning:" in out or "warning:" in err: status = "WARN"
    outl = [l for l in out.split("\n") if l.strip()]
    mism = []
    for k,e in enumerate(exp):
        if e is None or k >= len(outl): continue
        en = re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", e); an = re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", outl[k])
        if en and en != an[:len(en)]: mism.append("expected '%s' got '%s'" % (e, outl[k]))
    if mism and status == "OK": status = "DIFF"
    res.append((num, name, status, mism + ([err.strip().split("\n")[0]] if status in ("ERROR","WARN") else [])))
for r in res:
    if r[2] != "OK": print("%-8s %-30s %s | %s" % (r[0], r[1], r[2], " || ".join(r[3])[:300]))
print("examples:", len(res), "OK:", sum(r[2]=="OK" for r in res))
