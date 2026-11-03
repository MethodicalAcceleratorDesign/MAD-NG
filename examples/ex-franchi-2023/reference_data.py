#!/usr/bin/env python3
"""Unpack and verify the frozen LHC B1 reference outside the source tree."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path


def prepare(output):
    root=Path(__file__).resolve().parent/'lattice'
    manifest=json.loads((root/'manifest.json').read_text())
    output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True)
    for name,info in manifest['files'].items():
        source=root/info['stored_as'];content=source.read_bytes()
        if hashlib.sha256(content).hexdigest()!=info['stored_sha256']:
            raise ValueError('reference archive changed: '+name)
        if source.suffix=='.gz':content=gzip.decompress(content)
        if hashlib.sha256(content).hexdigest()!=info['sha256'] or len(content)!=info['bytes']:
            raise ValueError('reference lattice checksum mismatch: '+name)
        target=output/name
        if target.exists():
            if target.read_bytes()!=content:raise ValueError('refusing to overwrite a different reference lattice: '+str(target))
        else:target.write_bytes(content)
    return output,manifest


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    path,_=prepare(args.output);print(path)
