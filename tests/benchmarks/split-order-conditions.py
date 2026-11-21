#!/usr/bin/env python3
"""Check native splitting coefficients, noncommuting words and KMK moments.

DKD orders assume exact thick/kick subflows. KMK checks quadrature moments;
it does not assert high splitting order for arbitrary Hamiltonians.
"""
import argparse
import itertools
import json
import math
from pathlib import Path
import re
import subprocess


def literal(s):
    parts = s.strip().split('/')
    values = [float.fromhex(x) if '0x' in x else float(x) for x in parts]
    return values[0] if len(values) == 1 else values[0]/values[1]


def array(source, name):
    body = re.search(r'const num_t\s+'+name+r'\[\]\s*=\s*\{([^}]+)\}', source)[1]
    return [literal(x) for x in body.split(',') if x.strip()]


def native_stages(source, family, order):
    if family == 'DKD':
        d, k = array(source, f'yosh{order}_d'), array(source, f'yosh{order}_k')
        out = [(ch, v) for a, b in zip(d, k) for ch, v in [('A', a), ('B', b)]]
        out += [('A', d[-1])]
        out += [(ch, v) for i in range(len(d)-2, -1, -1)
                for ch, v in [('B', k[i]), ('A', d[i])]]
    else:
        k = array(source, f'boole{order}_k')
        text = re.search(r'const num_t\s+boole'+str(order)+r'_d\s*=\s*([^;]+)', source)[1]
        d = literal(text)
        out = [(ch, v) for b in k[:-1] for ch, v in [('B', b), ('A', d)]]
        out += [('B', k[-1])]
        out += [(ch, v) for b in k[-2::-1] for ch, v in [('A', d), ('B', b)]]
        if len(k) == 1:
            out += [('A', d), ('B', k[0])]
    return out


def word_errors(stages, order):
    p = {'': 1.}
    for ch, t, _ in stages:
        q = {}
        for word, v in p.items():
            for j in range(order-len(word)+1):
                key = word+ch*j
                q[key] = q.get(key, 0)+v*t**j/math.factorial(j)
        p = q
    return {n: max(abs(p.get(''.join(word), 0)-1/math.factorial(n))
                   for word in itertools.product('AB', repeat=n))
            for n in range(1, order+1)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mad', required=True, type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    source = (root/'src/mad_dynmap.cpp').read_text()
    run = subprocess.run([str(args.mad.resolve()), '-q', str(Path(__file__).with_name('split-coefficients.mad'))],
                         text=True, capture_output=True, check=True)
    stages = {}
    for line in run.stdout.splitlines():
        if line.startswith('SPLIT '):
            _, family, order, kind, value, index = line.split()
            stages.setdefault((family, int(order)), []).append((kind, float(value), int(index)))
    assert len(stages) == 10, 'missing integrators'
    results = []
    for (family, order), st in stages.items():
        expected = native_stages(source, family, order)
        assert [(ch, v.hex()) for ch, v, _ in st] == [(ch, v.hex()) for ch, v in expected], (family, order, 'native parity')
        half = len(st)//2
        assert [i for _, _, i in st] == list(range(-half, half+1)), (family, order, 'step indices')
        if family == 'DKD':
            errors = word_errors(st, order)
            result = dict(family=family, order=order, word_errors=errors)
        else:
            t, nodes = 0., []
            for ch, v, _ in st:
                if ch == 'A': t += v
                else: nodes.append((t, v))
            errors = {n: abs(sum(v*x**n for x, v in nodes)-1/(n+1)) for n in range(order)}
            result = dict(family=family, quadrature_order=order, moment_errors=errors)
        assert max(errors.values()) < 1e-12, (family, order, errors)
        results.append(dict(result, native_bit_parity=True, stages=len(st)))
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
