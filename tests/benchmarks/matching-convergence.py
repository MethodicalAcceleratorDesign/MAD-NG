"""Summarize native match logs; no physics evaluation or convergence inference."""
from pathlib import Path
import argparse,json,re
p=argparse.ArgumentParser();p.add_argument('log',type=Path);p.add_argument('--output',type=Path);a=p.parse_args()
runs=[];run=None;name=a.log.stem
for line in a.log.read_text(errors='replace').splitlines():
 m=re.search(r'\*\*\* Running (\S+) \*\*\*',line)
 if m:name=m[1]
 m=re.match(r'ncall=(\d+) \[([\d.]+)s\], fval=([^,]+), fstp=([^,]+), ccnt=(\d+)\.',line)
 if m:
  if run is None or int(m[1])<=run['evaluations'][-1]['call']:
   run={'name':name,'evaluations':[],'final':None};runs.append(run)
  run['evaluations'].append(dict(call=int(m[1]),CPU_seconds=float(m[2]),cost=float(m[3]),step=m[4],violations=int(m[5])))
 m=re.match(r'ncall=(\d+) \[([\d.]+)s\], fbst\[(\d+)\]=([^,]+), fstp=([^,]+), status=(\w+)\.',line)
 if m and run is not None:
  run['final']=dict(calls=int(m[1]),CPU_seconds=float(m[2]),best_call=int(m[3]),best_cost=float(m[4]),status=m[6])
for run in runs:
 values=run['evaluations'];run['minimum_observed_cost']=min(v['cost'] for v in values);run['minimum_observed_violations']=min(v['violations'] for v in values)
 if run['final'] is not None:
  best=next((v for v in values if v['call']==run['final']['best_call']),None)
  run['final']['best_violations']=best['violations'] if best else None
result={'log':str(a.log.resolve()),'qualification':'Native summaries only. Observed minima need not be the point selected by bstra; final contains the optimizer-reported best point/status. Calls include line-search trials, not outer iterations.','runs':runs}
text=json.dumps(result,indent=2)+'\n'
if a.output:a.output.write_text(text)
else:print(text,end='')
