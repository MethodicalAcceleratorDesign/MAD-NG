from pathlib import Path
import argparse,re

# Generate a private B2 case; sequence/data files remain in its example directory.
CAPTURE = """local b2_initial_twiss=twiss{sequence=lhcb2,method=4,save=true,observe=1}
local b2_initial_q1=b2_initial_twiss.q1%1
local b2_initial_q2=b2_initial_twiss.q2%1

"""
CLOSE = """do
local X=damap{nv=6,np=2,mo=1,po=1,vn={'x','px','y','py','t','pt','kf','kd'}}
MADX.kqtf_a81b2=MADX.kqtf_a81b2+X.kf
MADX.kqtd_a81b2=MADX.kqtd_a81b2+X.kd
lhcb2:cycle('IP1')
local function tunes()
 local _,flow=track{sequence=lhcb2,method=4,X0=X,save=false}
 return normal(flow[1])
end
local qx,qy=b2_initial_q1,b2_initial_q2
local status,F,ncall=match{
 command=tunes,
 jacobian=function(nf,_,J)
  J:set(1,1,nf:q1{1,1} or 0);J:set(1,2,nf:q1{1,2} or 0)
  J:set(2,1,nf:q2{1,1} or 0);J:set(2,2,nf:q2{1,2} or 0)
 end,
 variables={{name='kf',var='MADX.kqtf_a81b2',min=-.01,max=.01},{name='kd',var='MADX.kqtd_a81b2',min=-.01,max=.01}},
 equalities={{name='q1',expr=function(nf)return nf:q1{1}-qx end,tol=1e-10},{name='q2',expr=function(nf)return nf:q2{1}-qy end,tol=1e-10}},
 maxcall=20,info=1
}
print('CLOSED BUMP RESULT',status,F,ncall)
MADX.kqtf_a81b2=MADX.kqtf_a81b2:get0()
MADX.kqtd_a81b2=MADX.kqtd_a81b2:get0()
print('CLOSED BUMP STRENGTHS',string.format('%.17g',MADX.kqtf_a81b2),string.format('%.17g',MADX.kqtd_a81b2))
local tw=twiss{sequence=lhcb2,method=4,save=true,observe=1}
print('CLOSED BUMP TWISS',string.format('%.15g',tw.q1),string.format('%.15g',tw.q2),string.format('%.15g',tw['IP5'].mu1),string.format('%.15g',tw['IP5'].mu2))
assert(status=='FMIN' and abs(tw.q1-62-qx)<1e-9 and abs(tw.q2-60-qy)<1e-9)

end

"""

def once(text,old,new):
    assert text.count(old)==1, f'expected one occurrence of {old!r}'
    return text.replace(old,new)

parser=argparse.ArgumentParser(description='Prepare the LHC B2 closed-phase-bump diagnostic.')
parser.add_argument('source',type=Path)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
s=args.source.read_text()
s=once(s,"for _,bn in ipairs{'b1','b2'} do", "for _,bn in ipairs{'b2'} do")
s,n=re.subn(r'\bmaxcall\s*=\s*(?:250|100)\b(?=\s*,\s*info\s*=\s*4\b)','maxcall=100',s)
assert n==1,'expected one matching call budget'
if 'B2 phase bump tune closure failed' not in s:
    s=once(s,'-- Phase change',CAPTURE+'-- Phase change')
    s=once(s,'-- knobs families and sectors names',CLOSE+'-- knobs families and sectors names')
args.output.write_text(s)
