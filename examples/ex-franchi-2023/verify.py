#!/usr/bin/env python3
"""Verify the Franchi benchmark, negative controls and reproducible native exports."""
from __future__ import annotations
import argparse
import datetime
import hashlib
import json
import math
from pathlib import Path
import platform
import re
import subprocess
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mad',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--no-exports',action='store_true',help='omit the additional numeric exporters')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent;binary=args.mad.resolve();out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):parser.error('--output must be an empty directory')
    if not binary.is_file():parser.error('MAD-NG executable not found')
    sources=lambda:{p.name:digest(p) for p in sorted(root.iterdir()) if p.suffix in {'.mad','.py','.md'}}
    before=sources();binary_hash=digest(binary)
    result={'verified':False,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'host':platform.platform(),'binary':str(binary),'binary_sha256':binary_hash,
            'sources':before,'runs':[],'sensitivity':[],'exports':[],'export_bit_parity_checked':not args.no_exports}
    manifest=binary.parent/'source-manifest.json'
    if manifest.exists():result['binary_source_manifest']=json.loads(manifest.read_text())

    def run(name,arguments):
        log=out/(name+'.log')
        with log.open('w') as stream:
            completed=subprocess.run([str(binary),*arguments],cwd=root,text=True,stdout=stream,stderr=subprocess.STDOUT,timeout=600)
        completed.stdout=log.read_text()
        return completed,log

    try:
        listing,_=run('catalog',['-q',str(root/'run.mad'),'list'])
        if listing.returncode:raise RuntimeError('catalog failed')
        catalog=dict(line.split('\t')[1:] for line in listing.stdout.splitlines() if line.startswith('BLOCK\t'))
        if not catalog:raise RuntimeError('empty catalog')
        result['catalog']=catalog
        pass_line=re.compile(r'^PASS\s+(\S+)\s+cmap=(false|true)\s+checks=(\d+)\s+calls=(\d+)\s+CPU=([\d.]+)s$')
        counts={}
        for jit in ['on','off']:
            flags=['-q'] if jit=='on' else ['-joff','-q']
            for engine in ['lua','cpp']:
                name=f'{engine}-jit-{jit}'
                completed,log=run(name,[*flags,str(root/'run.mad'),'all',engine,'audit'])
                if completed.returncode:raise RuntimeError('benchmark failed: '+str(log))
                blocks={};metrics={};totals=[]
                for line in completed.stdout.splitlines():
                    match=pass_line.fullmatch(line)
                    if match:
                        block,cmap,nchecks,ncalls,seconds=match.groups()
                        if block in blocks or cmap!=('true' if engine=='cpp' else 'false'):raise RuntimeError('duplicate or wrong-engine result')
                        blocks[block]={'checks':int(nchecks),'calls':int(ncalls),'cpu_seconds':float(seconds)}
                    elif line.startswith('PASS total '):
                        total=re.fullmatch(r'PASS total checks=(\d+) twiss=(\d+) track=(\d+)',line)
                        if not total:raise RuntimeError('invalid totals')
                        totals.append(list(map(int,total.groups())))
                    elif line.startswith('CHECK\t'):
                        _,block,mode,label,ncheck,error,ratio=line.split('\t')
                        if mode!=engine:raise RuntimeError('wrong metric engine')
                        key=(block,label)
                        if key in metrics:raise RuntimeError('duplicate metric')
                        value={'count':int(ncheck),'max_error':float(error),'max_tolerance_fraction':float(ratio)}
                        if value['count']<=0 or not all(math.isfinite(value[k]) and 0<=value[k] for k in ['max_error','max_tolerance_fraction']) or value['max_tolerance_fraction']>1:
                            raise RuntimeError('invalid numerical metric')
                        metrics[key]=value
                if set(blocks)!=set(catalog):raise RuntimeError('missing or unexpected benchmark block')
                if len(totals)!=1 or totals[0][0]!=sum(v['checks'] for v in blocks.values()) or sum(totals[0][1:])!=sum(v['calls'] for v in blocks.values()):
                    raise RuntimeError('inconsistent total comparisons or physics calls')
                if any(b not in catalog for b,label in metrics):raise RuntimeError('unknown metric block')
                for block,record in blocks.items():
                    relevant=[dict(label=label,**v) for (b,label),v in metrics.items() if b==block]
                    if record['checks']<=0 or sum(v['count'] for v in relevant)!=record['checks']:raise RuntimeError('missing numerical comparisons: '+block)
                    if 'tracking' in catalog[block] and record['calls']<=0:raise RuntimeError('no native tracking/Twiss calls: '+block)
                    if block in counts and counts[block]!=record['checks']:raise RuntimeError('check counts differ between runs: '+block)
                    counts[block]=record['checks'];record['metrics']=relevant
                result['runs'].append({'engine':engine,'jit':jit,'log':str(log),'totals':dict(zip(['checks','twiss','track'],totals[0])),'blocks':blocks})
                print(name,'PASS',sum(v['checks'] for v in blocks.values()),'comparisons',flush=True)
        for engine in ['lua','cpp']:
            completed,log=run('guards-'+engine,['-q',str(root/'sensitivity.mad'),'selfcheck',engine])
            if completed.returncode or 'GUARDS PASS' not in completed.stdout:raise RuntimeError('guard self-check failed: '+str(log))
            faults={'missing-bpm':'BPM coverage','phase-sign':'horizontal phase: error',
                    'energy-scale':'Eq. 24 dispersion x: error','skew-sign':'Eq. 10 f1001: error',
                    'linear-kick':'linear turn map: error','missing-sextupole':'B71/C13 native gnfu 300000: error'}
            for fault,expected in faults.items():
                completed,log=run(fault+'-'+engine,['-q',str(root/'sensitivity.mad'),fault,engine])
                if completed.returncode==0 or expected not in completed.stdout or 'INJECTED FAULT WAS NOT DETECTED' in completed.stdout:
                    raise RuntimeError('fault not rejected by the intended check: '+str(log))
                result['sensitivity'].append({'engine':engine,'fault':fault,'rejected_by':expected,'log':str(log)})
        print('sensitivity PASS: six faults rejected in both engines',flush=True)
        if not args.no_exports:
            for name,exporter in [('base','export.mad'),('extra','export-extra.mad')]:
                data=out/name;data.mkdir(exist_ok=True)
                completed,log=run('export-'+name,['-q',str(root/exporter),str(data)])
                if completed.returncode:raise RuntimeError('numeric export failed: '+str(log))
                pairs=sorted(data.glob('*-cpp.tsv'))
                if not pairs:raise RuntimeError('no exported comparisons')
                for cpp in pairs:
                    lua=cpp.with_name(cpp.name.replace('-cpp.tsv','-lua.tsv'))
                    def native(path):
                        rows=[]
                        for line in path.read_text().splitlines():
                            if not line or line.startswith('#'):continue
                            row=list(map(float,line.split('\t')))
                            if not all(math.isfinite(v) for v in row[:4]):raise RuntimeError('nonfinite exported value: '+str(path))
                            rows.append((row[0],row[1],row[3].hex()))
                        if not rows or len({r[:2] for r in rows})!=len(rows):raise RuntimeError('empty or duplicate exported sample: '+str(path))
                        return sorted(rows)
                    a,b=native(cpp),native(lua)
                    if a!=b:raise RuntimeError('native Lua/C++ exports differ: '+cpp.name)
                    result['exports'].append({'case':name+'/'+cpp.name,'samples':len(a),'cpp_sha256':digest(cpp),'lua_sha256':digest(lua)})
                print('exports',name,'PASS',len(pairs),'native data pairs',flush=True)
        if before!=sources() or binary_hash!=digest(binary):raise RuntimeError('benchmark sources or executable changed during verification')
        result['verified']=True
    except Exception as error:
        result['failure']=str(error)
        raise
    finally:
        result['log_sha256']={p.name:digest(p) for p in sorted(out.glob('*.log'))}
        (out/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(out/'verification.json')


if __name__=='__main__':main()
