#!/usr/bin/env python3
"""Verify the ATS slides 19-26 controls in four fresh MAD-NG processes."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mad',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--slides',type=Path)
    args=parser.parse_args();binary=args.mad.resolve();root=Path(__file__).resolve().parent
    script=root/'check-lie.mad';out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):parser.error('--output must be empty')
    sources={'script_sha256':sha(script),'verifier_sha256':sha(Path(__file__)),'binary_sha256':sha(binary)}
    record=dict(verified=False,binary=str(binary),script=str(script),runs=[],**sources)
    manifest=binary.parent/'source-manifest.json'
    if manifest.exists():record['runtime_manifest']=json.loads(manifest.read_text())
    if args.slides:record['slides']={'path':str(args.slides.resolve()),'sha256':sha(args.slides)}
    record['known_limit_reproduced']='Nonstationary finite-jet exponential with a constant and nonlinear field; this is an expected diagnostic, not a low-order equality assertion.'
    rows={}
    try:
        for jit in ['on','off']:
            for engine in ['lua','cpp']:
                flags=['-q'] if jit=='on' else ['-joff','-q']
                result=subprocess.run([str(binary),*flags,str(script),engine],text=True,
                                      stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
                path=out/f'{engine}-jit-{jit}.log';path.write_text(result.stdout)
                if result.returncode:raise RuntimeError('check failed: '+str(path))
                match=re.search(r'^PASS\t'+engine+r'\t(\d+)$',result.stdout,re.M)
                if not match:raise RuntimeError('missing pass result: '+str(path))
                keys={'DRIFT','SEXT','COEFFICIENT','OFFAXIS','POLYNOMIAL'}
                rows[jit,engine]=[line.split('\t')[0:1]+line.split('\t')[2:]
                                  for line in result.stdout.splitlines() if line.split('\t')[0] in keys]
                record['runs'].append(dict(engine=engine,jit=jit,checks=int(match[1]),log=path.name,log_sha256=sha(path)))
                print(engine,jit,'PASS',match[1],flush=True)
            if rows[jit,'lua']!=rows[jit,'cpp']:raise RuntimeError('Lua/C++ diagnostic values differ: JIT '+jit)
        if sources!={'script_sha256':sha(script),'verifier_sha256':sha(Path(__file__)),'binary_sha256':sha(binary)}:
            raise RuntimeError('sources or binary changed during verification')
        record['diagnostic_lua_cpp_bit_parity']=True;record['verified']=True
    finally:(out/'verification.json').write_text(json.dumps(record,indent=2)+'\n')


if __name__=='__main__':main()
