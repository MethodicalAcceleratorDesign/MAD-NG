"""Compare explicit MAD FFI prototypes with their native header declarations."""
from pathlib import Path
import re,json
import sys
r=Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()/'src'
pat=re.compile(r'^\s*((?:const\s+)?\w+(?:\s*\*)*)\s+(mad_\w+)\s*\(([^;{}]*)\)\s*;',re.M)
def extract(s):
 s=re.sub(r'/\*.*?\*/','',s,flags=re.S);s=re.sub(r'//[^\n]*','',s)
 return {n:(ret.strip(),args) for ret,n,args in pat.findall(s)}
def normarg(a):
 a=a.strip();a=re.sub(r'\brestrict\b','',a)
 a=re.sub(r'\b\w+\s*((?:\[[^]]*\])+)$',lambda m:'*'*m[1].count('['),a)
 a=re.sub(r'\b\w+$','',a) if not a.endswith('*') and a!='void' else a
 a = re.sub(r'\s+','',a)
 for name in ('matrix','cmatrix','imatrix'): a=a.replace('struct'+name+'_*','struct'+name+'*')
 return a
def norm(v):return (re.sub(r'\s+','',v[0]),[normarg(a) for a in v[1].split(',')])
h={}
for p in r.glob('*.h'):h.update(extract(p.read_text()))
f=extract((r/'madl_cmad.mad').read_text())
diffs=[]
for n,a in f.items():
 if n in h and norm(a)!=norm(h[n]):diffs.append(dict(name=n,ffi=a,header=h[n],normalized=[norm(a),norm(h[n])]))
out=dict(ffi_prototypes=len(f),matched=sum(n in h for n in f),differences=diffs,without_header=[n for n in f if n not in h])
print(json.dumps(out,indent=2))
assert not diffs and not out['without_header'], 'C/FFI prototype mismatch'
