#!/usr/bin/env python3
"""Verify the Franchi benchmark, negative controls and reproducible native exports."""
from __future__ import annotations
import argparse
import datetime
import hashlib
import json
import math
import os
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
    parser.add_argument('--lhc',action='store_true',help='include the frozen LHC reference and its model controls')
    parser.add_argument('--no-exports',action='store_true',help='omit the additional numeric exporters')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent;binary=args.mad.resolve();out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):parser.error('--output must be an empty directory')
    if not binary.is_file():parser.error('MAD-NG executable not found')
    def sources():
        paths=[p for p in root.iterdir() if p.suffix in {'.mad','.py','.md','.json'}]
        paths.extend(p for p in (root/'lattice').iterdir() if p.is_file())
        return {str(p.relative_to(root)):digest(p) for p in sorted(paths)}
    before=sources();binary_hash=digest(binary);environment=os.environ.copy()
    reference_manifest=None
    if args.lhc:
        from reference_data import prepare
        inputs,reference_manifest=prepare(out/'lattice')
        environment['MAD_FRANCHI_LHC']=str(inputs)
    result={'verified':False,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'host':platform.platform(),'binary':str(binary),'binary_sha256':binary_hash,
            'sources':before,'runs':[],'sensitivity':[],'exports':[],'export_bit_parity_checked':not args.no_exports,
            'reference_data':reference_manifest,'lhc':args.lhc}
    manifest=binary.parent/'source-manifest.json'
    if manifest.exists():result['binary_source_manifest']=json.loads(manifest.read_text())

    def run(name,arguments):
        log=out/(name+'.log')
        with log.open('w') as stream:
            completed=subprocess.run([str(binary),*arguments],cwd=root,text=True,stdout=stream,stderr=subprocess.STDOUT,timeout=600,env=environment)
        completed.stdout=log.read_text()
        return completed,log

    try:
        listing,_=run('catalog',['-q',str(root/'ex-franchi-2023.mad'),'list'])
        if listing.returncode:raise RuntimeError('catalog failed')
        catalog=dict(line.split('\t')[1:] for line in listing.stdout.splitlines() if line.startswith('BLOCK\t'))
        if not catalog:raise RuntimeError('empty catalog')
        inventory=json.loads((root/'equations.json').read_text())
        expected={p+str(i) for p,n in [('',53),('A',52),('B',101),('C',93)] for i in range(1,n+1)}
        equations=inventory['equations']
        if len(equations)!=len(expected) or {e['id'] for e in equations}!=expected:
            raise RuntimeError('incomplete or duplicate paper equation inventory')
        optional={'machines','lhc-chromatic-basis'}
        if any(not e['blocks'] or set(e['blocks'])-set(catalog)-optional for e in equations):
            raise RuntimeError('equation inventory references a missing executable block')
        result['equation_inventory']={'count':len(equations),'sha256':digest(root/'equations.json')}
        if args.lhc:
            catalog['lhc-chromatic-basis']='tracking'
            catalog['lhc-canonical']='tracking'
        selection=','.join(catalog)
        result['catalog']=catalog
        machine_values={};cell_maps={}
        pass_line=re.compile(r'^PASS\s+(\S+)\s+cmap=(false|true)\s+checks=(\d+)\s+calls=(\d+)\s+CPU=([\d.]+)s$')
        counts={}
        for jit in ['on','off']:
            flags=['-q'] if jit=='on' else ['-joff','-q']
            for engine in ['lua','cpp']:
                name=f'{engine}-jit-{jit}'
                completed,log=run(name,[*flags,str(root/'ex-franchi-2023.mad'),selection,engine,'audit'])
                if completed.returncode:raise RuntimeError('benchmark failed: '+str(log))
                blocks={};metrics={};totals=[];values={};coefficients={}
                for line in completed.stdout.splitlines():
                    match=pass_line.fullmatch(line)
                    if match:
                        block,cmap,nchecks,ncalls,seconds=match.groups()
                        if block in blocks or cmap!=('true' if engine=='cpp' else 'false'):raise RuntimeError('duplicate or wrong-engine result')
                        blocks[block]={'checks':int(nchecks),'calls':int(ncalls),'cpu_seconds':float(seconds)}
                    elif line.startswith('LHC_MAP\t'):
                        _,method,coordinate,mono,value=line.split('\t')
                        key=(int(method),int(coordinate),mono);number=float(value)
                        if not args.lhc or key in coefficients or not math.isfinite(number):raise RuntimeError('invalid LHC map coefficient')
                        coefficients[key]=number.hex()
                    elif line.startswith('VALUE\t'):
                        _,block,mode,series,obs,x,expected,native,alternative=line.split('\t')
                        if block!='lhc-chromatic-basis' or mode!=engine or not args.lhc:raise RuntimeError('unexpected machine value')
                        key=(series,int(obs),int(x));row=[int(obs),int(x),float(expected),float(native),float(alternative)]
                        if key in values or not all(math.isfinite(v) for v in row[:4]):raise RuntimeError('invalid machine sample')
                        values[key]=row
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
                if args.lhc:
                    expected={(series,obs,x) for series in ['lhc-basis-api','lhc-basis-paper'] for obs in range(1,5) for x in range(1,5)}
                    expected|={('lhc-basis-generator',obs,x) for obs in range(1,5) for x in [2,4]}
                    if set(values)!=expected:raise RuntimeError('incomplete LHC values')
                    machine_values[jit,engine]=values
                    if len(coefficients)<100:raise RuntimeError('missing LHC cell map coefficients')
                    cell_maps[jit,engine]=coefficients
                result['runs'].append({'engine':engine,'jit':jit,'log':str(log),'totals':dict(zip(['checks','twiss','track'],totals[0])),'blocks':blocks})
                print(name,'PASS',sum(v['checks'] for v in blocks.values()),'comparisons',flush=True)
        for engine in ['lua','cpp']:
            completed,log=run('guards-'+engine,['-q',str(root/'sensitivity.mad'),'selfcheck',engine])
            if completed.returncode or 'GUARDS PASS' not in completed.stdout:raise RuntimeError('guard self-check failed: '+str(log))
            faults={'missing-bpm':'BPM coverage','phase-sign':'horizontal phase: error',
                    'energy-scale':'Eq. 24 dispersion x: error','skew-sign':'Eq. 10 f1001: error',
                    'linear-kick':'linear turn map: error','missing-sextupole':'B71/C13 native gnfu 300000: error',
                    'frame-term':'B77 intrinsic generator after frame conversion: error',
                    'orbit-term':'B77 full generator after frame and orbit conversion: error',
                    'time-kick':'6D symplecticity through degree three: error'}
            for fault,expected in faults.items():
                completed,log=run(fault+'-'+engine,['-q',str(root/'sensitivity.mad'),fault,engine])
                if completed.returncode==0 or expected not in completed.stdout or 'INJECTED FAULT WAS NOT DETECTED' in completed.stdout:
                    raise RuntimeError('fault not rejected by the intended check: '+str(log))
                result['sensitivity'].append({'engine':engine,'fault':fault,'rejected_by':expected,'log':str(log)})
        print('sensitivity PASS: nine faults rejected in both engines',flush=True)
        if args.lhc:
            for jit in ['on','off']:
                lua,cpp=machine_values[jit,'lua'],machine_values[jit,'cpp']
                if any(lua[k][3].hex()!=cpp[k][3].hex() for k in lua):raise RuntimeError('LHC native Lua/C++ results differ: JIT '+jit)
            if cell_maps['on','lua']!=cell_maps['on','cpp'] or cell_maps['off','lua']!=cell_maps['off','cpp']:
                raise RuntimeError('LHC cell Lua/C++ coefficient mismatch')
            result['lhc_cell_coefficients']=len(cell_maps['on','lua'])
            result['lhc_native_bit_parity']=True
        if not args.no_exports:
            for name,exporter in [('base','export.mad'),('extra','export-extra.mad')]:
                data=out/'data' if name=='base' else out/'data'/'extra';data.mkdir(parents=True,exist_ok=True)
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
        if args.lhc and not args.no_exports:
            extra=out/'data'/'extra'
            for engine in ['lua','cpp']:
                for series in ['lhc-basis-api','lhc-basis-paper','lhc-basis-generator']:
                    rows=[row for key,row in sorted(machine_values['on',engine].items()) if key[0]==series]
                    path=extra/(series+'-'+engine+'.tsv')
                    path.write_text('# observable\tx\treference\tnative\talternative\n'+''.join('\t'.join(format(v,'.17g') for v in row)+'\n' for row in rows))
            completed,log=run('export-lhc',['-q',str(root/'export-lhc.mad'),str(out/'data')])
            if completed.returncode:raise RuntimeError('LHC Jacobian export failed: '+str(log))
        if args.lhc:prepare(out/'lattice')
        if before!=sources() or binary_hash!=digest(binary):raise RuntimeError('benchmark sources or executable changed during verification')
        if not args.no_exports:
            mad_sources={k:v for k,v in before.items() if '/' not in k and k.endswith('.mad')}
            provenance={'binary':str(binary),'binary_sha256':binary_hash,'reference_data':reference_manifest,
                        'runtime_snapshot':result.get('binary_source_manifest',{}).get('commit'),
                        'lhc':args.lhc,'exporter_sha256':mad_sources,
                        'data_sha256':{p.name:digest(p) for p in sorted((out/'data').glob('*.tsv'))}}
            (out/'data-provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
            provenance={'binary':str(binary),'binary_sha256':binary_hash,'source_sha256':mad_sources,
                        'reference_data':reference_manifest,
                        'data_sha256':{p.name:digest(p) for p in sorted((out/'data'/'extra').glob('*.tsv'))}}
            (out/'data'/'extra'/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
        result['verified']=True
    except Exception as error:
        result['failure']=str(error)
        raise
    finally:
        result['log_sha256']={p.name:digest(p) for p in sorted(out.glob('*.log'))}
        (out/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(out/'verification.json')


if __name__=='__main__':main()
