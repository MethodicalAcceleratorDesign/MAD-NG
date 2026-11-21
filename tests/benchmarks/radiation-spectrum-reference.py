from pathlib import Path
import subprocess,json,math,argparse,tempfile
import numpy as np
parser=argparse.ArgumentParser(description='Check native synchrotron photon quantiles against the K5/3 integral; requires numpy.')
parser.add_argument('--mad',required=True,type=Path)
parser.add_argument('--output',type=Path)
args=parser.parse_args()
points=sorted(set([0,1e-9,1e-6,1e-3,.1,.5,.7-1e-14,.7,.7+1e-14,.9,.9132260271183847-1e-14,.9132260271183847,.9132260271183847+1e-14,.99,1-.0000841363-1e-14,1-.0000841363,1-.0000841363+1e-14]+[1-2.**(-n) for n in [16,24,32,40,48,52,53]]))
with tempfile.TemporaryDirectory(prefix='mad-spectrum-') as tmp:
 script=Path(tmp)/'native.mad'
 script.write_text('local f=MAD._C.mad_rad_InvSynFracInt\nfor _,p in ipairs{'+','.join(format(x,'.17g') for x in points)+'} do MAD.utility.printf("%.17g %.17g\\n",p,f(p)) end\n')
 text=subprocess.check_output([str(args.mad.resolve()),'-q',str(script)],text=True)
# K_nu(t)=integral exp(-t cosh(u))*cosh(nu*u)du.
# Integrating (t-q)K_5/3(t) over t in [q,infinity) gives the survival below.
# CDF uses -expm1 to avoid subtraction near q=0; integrate u in [0,160].
def integrate(q,survival,n):
 z,v=np.polynomial.legendre.leggauss(n);u=(np.arange(160)[:,None]+(z+1)/2).ravel();weights=np.tile(v/2,160)
 c=np.cosh(u);base=np.cosh(5*u/3)/(c*c)
 f=np.exp(-q*c) if survival else -np.expm1(-q*c)
 return float(np.dot(weights,base*f))*3/(5*math.pi)
rows=[]
for line in text.splitlines():
 p,q=map(float,line.split());survival=p>.5;target=1-p if survival else p
 a=integrate(q,survival,16);b=integrate(q,survival,24)
 rows.append(dict(p=p,quantile=q,tail=survival,reference=b,target=target,relative_probability_error=abs(b-target)/target if target else abs(b-target),quadrature_change=abs(a-b)))
result=({'derivation':'S(q)=3/(5*pi)*integral_0^infinity cosh(5*u/3)/cosh(u)^2 * exp(-q*cosh(u)) du. Complement uses expm1. K_5/3 photon-number spectrum; normalized integral=5*pi/3.','quadrature':'Gauss-Legendre16 and24 per unit interval on[0,160]','rows':rows})
if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
print('points',len(rows),'max_relative_probability_error',max(x['relative_probability_error'] for x in rows),'max_quadrature_change',max(x['quadrature_change'] for x in rows))
for x in rows:
 if x['relative_probability_error']>1e-8:print(x)
assert max(abs(x['reference']-x['target']) for x in rows)<2e-14
assert max(x['relative_probability_error'] for x in rows if x['target']>=1e-12)<1e-11
assert max(x['relative_probability_error'] for x in rows)<1e-6
assert all(b['quantile']>a['quantile'] for a,b in zip(rows,rows[1:]))
