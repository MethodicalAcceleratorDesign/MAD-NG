#!/usr/bin/env python3
"""
Reference Taylor coefficients of the Faddeeva function w(z) = exp(-z^2) erfc(-i z)
-----------------------------------------------------------------------------------

For a point z0 of the complex plane, print the coefficients c_k, k = 0..K, of

    w(z0 + d) = sum_k c_k d^k

with a relative accuracy far beyond the double precision (about 100 digits), for ANY z0:

  |z0| <= 30      Maclaurin series of w (entire function) for c_0, then the exact recurrence
                  (k+1) c_(k+1) = -2 (z0 c_k + c_(k-1)),  c_1 = -2 z0 c_0 + 2i/sqrt(pi).
                  The precision is increased with |z0|^2 and K to absorb the cancellations of the
                  series (exp(|z0|^2)) and of the recurrence ((2|z0|^2)^k/k!).
  |z0| >  30      Im z0 >= 0: asymptotic expansion, derived term by term, summed up to its
                  smallest term (relative accuracy exp(-|z0|^2) < 1e-390):
                    c_k = i/sqrt(pi) (-1)^k sum_m (2m-1)!!/2^m binom(2m+k,k) z0^-(2m+1+k)
                  Im z0 <  0: reflection w(z) = 2 exp(-z^2) - w(-z), with the Taylor
                  coefficients of exp(-z^2) from their recurrence.

The three methods are independent and agree to better than 1e-70 where they overlap, see
--check. Nothing but the Python standard library is used (decimal), unlimited exponents.

Usage:
  wf_reference.py [-k K] X Y [X Y ...]       coefficients for the points (X,Y), one point per line
  wf_reference.py [-k K] -f FILE             points read from FILE (two numbers per line)
  wf_reference.py [-k K] --grid              a grid of the plane, from |z| = 0.1 to 1e4
  wf_reference.py --check                    self-consistency of the three methods

Output, one line per point:  X Y Re(c_0) Im(c_0) Re(c_1) Im(c_1) ...  (17 digits, 'inf' if the
coefficient overflows a double). Used to check wf and erfcx of the GTPSA (tests/utests/tpsa.mad, testWfReference).
"""

import sys, math, argparse
from decimal import Decimal as D, getcontext, MAX_EMAX, MIN_EMIN

getcontext().Emax, getcontext().Emin = MAX_EMAX, MIN_EMIN

class C:                                   # minimal complex arithmetic on Decimal
    __slots__ = ('r', 'i')
    def __init__(s, r, i=D(0)): s.r, s.i = D(r), D(i)
    def __add__(a, b): return C(a.r+b.r, a.i+b.i)
    def __sub__(a, b): return C(a.r-b.r, a.i-b.i)
    def __neg__(a): return C(-a.r, -a.i)
    def __mul__(a, b):
        if isinstance(b, C): return C(a.r*b.r - a.i*b.i, a.r*b.i + a.i*b.r)
        return C(a.r*b, a.i*b)
    def __truediv__(a, b):
        if isinstance(b, C):
            n = b.r*b.r + b.i*b.i
            return C((a.r*b.r + a.i*b.i)/n, (a.i*b.r - a.r*b.i)/n)
        return C(a.r/b, a.i/b)
    def abs2(a): return a.r*a.r + a.i*a.i

def pi_dec():                              # Machin, at the current precision
    getcontext().prec += 5
    def atan_inv(n):
        x = D(1)/n; t = x; s = x; k = 1; n2 = n*n
        while abs(t) > D(10)**(-getcontext().prec-2):
            t = -t/n2; k += 2; s += t/k
        return s
    p = 4*(4*atan_inv(5) - atan_inv(239))
    getcontext().prec -= 5
    return +p

def sincos(x):                             # exact reduction mod 2 pi, then Taylor series
    extra = max(0, int(abs(x).adjusted()) + 1) if x != 0 else 0
    getcontext().prec += extra
    twopi = 2*pi_dec()
    x = x - twopi*(x/twopi).to_integral_value(rounding='ROUND_FLOOR')
    getcontext().prec -= extra
    s = c = D(0); t = D(1); k = 0
    while True:
        r = k % 4
        if   r == 0: c += t
        elif r == 1: s += t
        elif r == 2: c -= t
        else:        s -= t
        k += 1; t = t*x/k
        if abs(t) < D(10)**(-getcontext().prec-3) and k > 5: break
    return s, c

def cexp(z):
    e = z.r.exp(); s, c = sincos(z.i); return C(e*c, e*s)

def maclaurin(z0, K):                      # |z0| <= 30, any quadrant
    n2 = float(z0.abs2())
    getcontext().prec = int(0.9*n2) + 90 + 3*K
    z2 = z0*z0; t = z0; F = z0; n = 0
    thr = D(10)**(-getcontext().prec-5)
    while True:                            # F(z) = sum z^(2n+1)/(n! (2n+1)), w = e^-z2 (1 + 2i F/sqrt(pi))
        n += 1; t = t*z2/n; F = F + t/(2*n+1)
        if n > n2 and t.abs2() < thr*thr: break
    sp = pi_dec().sqrt()
    w0 = cexp(-z2) * (C(1) + C(0, 2)*F/sp)
    c = [w0, C(0, 2)/sp - z0*w0*2]
    for k in range(1, K):
        c.append((z0*c[k] + c[k-1])*(-2)/(k+1))
    return c

def asymptotic(z0, K):                     # Im z0 >= 0, |z0| large
    isp = C(0, 1)/pi_dec().sqrt()
    inv = C(1)/z0; inv2 = inv*inv; res = []
    for k in range(K+1):
        pw = C(1)
        for _ in range(k+1): pw = pw*inv   # z0^-(k+1)
        tot = C(0); prev = None; m = 0
        dbl = D(1)                         # (2m-1)!!/2^m
        while True:
            term = pw*(dbl*D(math.comb(2*m+k, k)))
            a = term.abs2()
            if prev is not None and a > prev and m > 3: break        # smallest term reached
            tot = tot + term; prev = a
            if m > 3 and a*D(10)**(2*(getcontext().prec-10)) < tot.abs2(): break
            m += 1; dbl = dbl*(2*m-1)/2; pw = pw*inv2
        res.append(isp*tot*(1 if k % 2 == 0 else -1))
    return res

def reflection(z0, K):                     # Im z0 < 0, |z0| large: w(z) = 2 exp(-z^2) - w(-z)
    cw = asymptotic(-z0, K)
    g = cexp(-(z0*z0)); e = [g, g*z0*(-2)]
    for k in range(1, K): e.append((z0*e[k] + e[k-1])*(-2)/(k+1))
    return [e[k]*2 - cw[k]*(1 if k % 2 == 0 else -1) for k in range(K+1)]

def coefficients(x, y, K=14, prec=120):
    """c_0..c_K (C objects) of w(z0+d) at z0 = x + i y (x, y floats or Decimals)."""
    if not (math.isfinite(float(x)) and math.isfinite(float(y))): raise ValueError("finite point expected")
    getcontext().prec = prec
    z0 = C(D(x), D(y))
    if float(z0.abs2()) <= 900:
        return maclaurin(z0, K)
    getcontext().prec = prec
    return asymptotic(z0, K) if y >= 0 else reflection(z0, K)

def tofloat(d):
    try: return float(d)
    except OverflowError: return math.inf if d > 0 else -math.inf

def line(x, y, K):
    cs = coefficients(x, y, K)
    return "%r %r " % (float(x), float(y)) + " ".join("%.17e %.17e" % (tofloat(c.r), tofloat(c.i)) for c in cs)

def grid():
    rs = [0.1, 0.5, 1, 2, 3, 4, 4.5, 5, 5.5, 5.8, 5.9, 6, 6.1, 6.5, 7, 8, 10, 15, 25, 40, 99, 101, 200, 400, 1000, 10000]
    for r in rs:
        for a in range(0, 360, 7):         # oblique angles, no point exactly on an axis
            th = math.radians(a + 0.5); yield r*math.cos(th), r*math.sin(th)
    for x in (0.5, 2, 4, 5, 6, 7, 10, 50, 1000, -0.5, -2, -4, -5, -6, -7, -10, -50):
        for y in (1e-9, -1e-9, 1e-3, -1e-3, 0.1, -0.1, 0.0):     # near and on the real axis
            yield float(x), y
    for y in (0.5, 2, 6, 10, 50, 1000, -0.5, -2, -6, -10, -50):   # on the imaginary axis
        yield 0.0, float(y)

def check():
    """The three methods agree where they overlap."""
    def rel(a, b):
        d = max(abs(a.r-b.r), abs(a.i-b.i)); s = max(abs(b.r), abs(b.i), D(10)**-300); return float(d/s)
    worst = 0.0
    for (x, y) in [(25., 10.), (12., 18.), (3., 26.), (-20., 12.), (0.5, 28.), (28., 0.0)]:
        getcontext().prec = 120; z0 = C(D(x), D(y)); a = asymptotic(z0, 14); m = maclaurin(z0, 14)
        e = max(rel(a[k], m[k]) for k in range(15)); worst = max(worst, e)
        print("asymptotic vs maclaurin   z0=(%g,%g)  %.1e" % (x, y, e))
    for (x, y) in [(-20., -15.), (5., -26.), (24., -3.), (1., -25.), (-27., -1.)]:
        getcontext().prec = 120; z0 = C(D(x), D(y)); r = reflection(z0, 14); m = maclaurin(z0, 14)
        e = max(rel(r[k], m[k]) for k in range(15)); worst = max(worst, e)
        print("reflection vs maclaurin   z0=(%g,%g)  %.1e" % (x, y, e))
    for (x, y) in [(0.3, 0.2), (3., -2.), (-5., 1.)]:     # the ODE is satisfied exactly
        getcontext().prec = 120; c = coefficients(x, y, 14); z0 = C(D(x), D(y)); sp = pi_dec().sqrt()
        e = 0.0
        for k in range(1, 14):
            r = c[k+1]*(k+1) + (z0*c[k] + c[k-1])*2
            e = max(e, float(max(abs(r.r), abs(r.i))/max(abs(c[k].r), abs(c[k].i), D(10)**-300)))
        worst = max(worst, e); print("recurrence residual       z0=(%g,%g)  %.1e" % (x, y, e))
    print("worst %.1e %s" % (worst, "OK" if worst < 1e-60 else "FAILED"))
    return worst < 1e-60

def main():
    ap = argparse.ArgumentParser(description="Reference Taylor coefficients of the Faddeeva function")
    ap.add_argument('-k', type=int, default=14, help="highest order (default 14)")
    ap.add_argument('-f', metavar='FILE', help="file with one point 'x y' per line")
    ap.add_argument('--grid', action='store_true', help="print a grid of the plane")
    ap.add_argument('--check', action='store_true', help="self-consistency of the methods")
    ap.add_argument('xy', nargs='*', type=float, help="x y [x y ...]")
    a = ap.parse_args()
    if a.check: sys.exit(0 if check() else 1)
    if a.grid:  pts = list(grid())
    elif a.f:   pts = [tuple(map(float, l.split()[:2])) for l in open(a.f) if l.strip()]
    else:
        if len(a.xy) % 2: ap.error("x y pairs expected")
        pts = list(zip(a.xy[0::2], a.xy[1::2]))
    for (x, y) in pts: print(line(x, y, a.k))

if __name__ == '__main__':
    main()
