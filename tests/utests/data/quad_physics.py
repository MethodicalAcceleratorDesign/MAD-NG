"""Regenerate data/quad_physics.dat from the mechanical Lorentz equations."""
import cmath
import math
import sys


def cases():
    beams = [(0.93827208816, 1.0, 1), (0.00051099895069, 3.0, -1), (193.7, 1000.0, 82)]
    fields = [(1, 1, 0, .3, 0, False), (1, 1, 0, .3, .13, False),
              (-1, 1, -.15, -.3, .13, True), (1, -1, .15, 0, .3, False),
              (-1, -1, 0, 1e-12, -2e-12, False), (-1, -1, 0, 0, 0, False)]
    for mass, energy, charge in beams:
        pc = math.sqrt((energy-mass)*(energy+mass))
        beta = pc/energy
        for edir, sdir, delta, k1, k1s, extra in fields:
            p = 1+delta
            pt = (p*p-1)/(math.sqrt(p*p+(mass/pc)**2)+1/beta)
            yield dict(mass=mass, energy=energy, charge=charge, edir=edir, sdir=sdir,
                       l=1.2, k1=k1/abs(charge), k1s=k1s/abs(charge),
                       k2=(1.2 if extra else 0)/abs(charge),
                       k2s=(.4 if extra else 0)/abs(charge),
                       x0=[.01, .04, -.02, -.03, .001, pt])


def derivative(case, column, steps):
    beta = math.sqrt(1-(case['mass']/case['energy'])**2)
    z = [complex(v) for v in case['x0']]
    k = [complex(case[key]) for key in ('k1', 'k1s', 'k2', 'k2s')]
    h = 1e-25
    if column < 6:
        z[column] += 1j*h
    else:
        k[column-6] += 1j*h
    kn, ks, k2, ks2 = [v*case['charge']*case['edir'] for v in k]

    def rhs(v):
        x, px, y, py, t, pt = v
        ps = cmath.sqrt(1+2*pt/beta+pt*pt-px*px-py*py)
        by = kn*x-ks*y+k2/2*(x*x-y*y)-ks2*x*y
        bx = kn*y+ks*x+k2*x*y+ks2/2*(x*x-y*y)
        return [px/ps, -by, py/ps, bx, 1/beta-(1/beta+pt)/ps, 0j]

    ds = case['l']*case['sdir']/steps
    for _ in range(steps):
        a = rhs(z)
        b = rhs([v+ds*w/2 for v, w in zip(z, a)])
        c = rhs([v+ds*w/2 for v, w in zip(z, b)])
        d = rhs([v+ds*w for v, w in zip(z, c)])
        z = [v+ds*(a0+2*b0+2*c0+d0)/6 for v, a0, b0, c0, d0 in zip(z, a, b, c, d)]
    return [v.imag/h for v in z]


def lua(value):
    if isinstance(value, list):
        return '{'+', '.join(map(lua, value))+'}'
    return format(value, '.17g')


def main():
    print('-- Independent Lorentz reference; regenerate with data/quad_physics.py.')
    print('-- RK4 complex-step derivatives: coordinates (1..6), normal/skew strengths (7,8).')
    print('return {')
    error = 0
    for case in cases():
        columns = []
        for j in range(8):
            a, b = derivative(case, j, 1024), derivative(case, j, 2048)
            error = max(error, max(abs(x-y) for x, y in zip(a, b)))
            columns.append([y+(y-x)/15 for x, y in zip(a, b)])
        case['J'] = [list(row) for row in zip(*columns)]
        print('  { '+', '.join(key+'='+lua(case[key]) for key in ('mass', 'energy', 'charge'))+',')
        print('    '+', '.join(key+'='+lua(case[key]) for key in ('edir', 'sdir', 'l'))+',')
        print('    '+', '.join(key+'='+lua(case[key]) for key in ('k1', 'k1s', 'k2', 'k2s'))+',')
        print('    x0='+lua(case['x0'])+', J={')
        for row in case['J']:
            print('      '+lua(row)+',')
        print('    } },')
    print('}')
    print('Maximum step-halving discrepancy:', error, file=sys.stderr)


if __name__ == '__main__':
    main()
