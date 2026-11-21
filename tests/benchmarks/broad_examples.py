from pathlib import Path
import argparse, subprocess, json, os, shutil, time, hashlib, signal
p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--mad',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--timeout',type=float,help='optional wall-clock limit; disabled by default');p.add_argument('--maxcall',type=int,default=100,help='evaluation cap per solve; 0 preserves the script budget');p.add_argument('--resume',action='store_true');p.add_argument('--retry-timeouts',action='store_true');p.add_argument('--select');a=p.parse_args()
if a.maxcall<0 or a.timeout is not None and a.timeout<=0:p.error('maxcall must be nonnegative and timeout positive')
r=a.repo.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
hook=Path(__file__).with_name('example-curvature-run.mad').resolve()
files=subprocess.check_output(['git','grep','-l','-E',r'match[[:space:]]*\{','--','examples/*.mad','examples/**/*.mad'],cwd=r,text=True).splitlines()
cases=[]
for f in files:
 path=Path(f)
 if path.parent.name=='ex-franchi-2023':
  cases.append({'path':str(path.parent/'ex-franchi-2023.mad'),'args':[path.stem,'both'],'source':f})
 else: cases.append({'path':f,'args':[],'source':f})
manifest={'head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip(),'binary':str(a.mad.resolve()),'binary_sha256':hashlib.sha256(a.mad.read_bytes()).hexdigest(),'timeout':a.timeout,'maxcall':a.maxcall,'cases':cases,'script_sha256':{f:hashlib.sha256((r/f).read_bytes()).hexdigest() for f in files},'runs':[]}
result=out/'results.json'
if a.resume and result.exists():
 previous=json.loads(result.read_text())
 if previous.get('maxcall',0)!=a.maxcall:raise SystemExit('cannot resume: changed maxcall')
 for key in ['binary_sha256','script_sha256','cases']:
  if previous[key]!=manifest[key]:raise SystemExit('cannot resume: changed '+key)
 previous.setdefault('resume_heads',[]).append(manifest['head'])
 manifest=previous
completed={(x['case'],x['mode']) for x in manifest['runs'] if not (a.retry_timeouts and x['timeout'])}
def save():
 temp=out/'results.tmp';temp.write_text(json.dumps(manifest,indent=2)+'\n');temp.replace(result)
save()
def ignored(directory,names):
 omitted=set(shutil.ignore_patterns('__pycache__','__tmp','.git')(directory,names))
 for name in names:
  path=Path(directory)/name
  if path.is_symlink() and not path.exists():
   omitted.add(name)
   manifest.setdefault('dangling_input_links',[]).append(str(path))
 return omitted
for n,case in enumerate(cases):
 if a.select and a.select not in case['source']:continue
 for mode in (['plain','interpolated'] if n%2==0 else ['interpolated','plain']):
  if (case['source'],mode) in completed:continue
  tree=out/mode
  directory=Path(case['path']).parent
  dest=tree/directory
  if not dest.exists():
   shutil.copytree(r/directory,dest,ignore=ignored)
  if directory.name=='ex-lhc-omc-rdts' and not (tree/'examples/ex-lhc').exists():shutil.copytree(r/'examples/ex-lhc',tree/'examples/ex-lhc',ignore=ignored)
  attempt=sum(x['case']==case['source'] and x['mode']==mode for x in manifest['runs'])
  suffix='-retry-'+str(attempt) if attempt else ''
  log=out/(str(n).zfill(2)+'-'+Path(case['source']).stem+'-'+mode+suffix+'.log')
  env=os.environ.copy();env.update(EXAMPLE_CURVATURE=mode,EXAMPLE_MAXCALL=str(a.maxcall),PATH='/opt/local/bin:'+env.get('PATH',''))
  start=time.monotonic();timedout=False
  with log.open('w') as f:
   proc=subprocess.Popen([str(a.mad.resolve()),'-q',str(hook),Path(case['path']).name,*case['args']],cwd=dest,stdout=f,stderr=subprocess.STDOUT,env=env,start_new_session=True)
   try:code=proc.wait(timeout=a.timeout)
   except subprocess.TimeoutExpired:
    timedout=True;os.killpg(proc.pid,signal.SIGTERM)
    try:code=proc.wait(timeout=3)
    except subprocess.TimeoutExpired:os.killpg(proc.pid,signal.SIGKILL);code=proc.wait()
  text=log.read_text(errors='replace');rows=[x.split('\t') for x in text.splitlines() if x.startswith('EXAMPLE MATCH\t')]
  run={'case':case['source'],'mode':mode,'returncode':code,'timeout':timedout,'time_limit':a.timeout,'wall':time.monotonic()-start,'matches':rows,'complete':'EXAMPLE DONE\t' in text,'log':str(log),'tail':text.splitlines()[-8:]}
  manifest['runs'].append(run);save()
  print(n+1,len(cases),case['source'],mode,code,'timeout' if timedout else '',len(rows),round(run['wall'],2),flush=True)
