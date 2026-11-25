/*
 o-----------------------------------------------------------------------------o
 |
 | TPSA functions module implementation
 |
 | Methodical Accelerator Design - Copyright (c) 2016+
 | Support: http://cern.ch/mad  - mad at cern.ch
 | Authors: L. Deniau, laurent.deniau at cern.ch
 | Contrib: C. Tomoiaga   (Initial feasibility implementation)
 |          A. E. Scurria (Numerical stability for orders >6)
 |
 o-----------------------------------------------------------------------------o
 | You can redistribute this file and/or modify it under the terms of the GNU
 | General Public License GPLv3 (or later), as published by the Free Software
 | Foundation. This file is distributed in the hope that it will be useful, but
 | WITHOUT ANY WARRANTY OF ANY KIND. See http://gnu.org/licenses for details.
 o-----------------------------------------------------------------------------o
*/

#include <string.h>
#include <float.h>
#include <complex.h>

#include "mad_log.h"
#include "mad_cst.h"
#include "mad_num.h"
#include "mad_tpsa_impl.h"
#include "mad_ctpsa_impl.h"

// --- local ------------------------------------------------------------------o

#define DBG_SERIES 0

enum { MANUAL_EXPANSION_ORD = 6 };

static inline void
fun_taylor_h (const T *a, T *c, ord_t n, const NUM ord_coef[])
{
  assert(a && c && ord_coef);
  assert(n >= 1); // ord 0 treated outside

  T *acp = GET_TMPX(c);
  FUN(copy)(a,acp);               // copy of a
  FUN(seti)(acp,0,0,0);           // (a-a_0)
  FUN(setval)(c,ord_coef[n]);     // f(a_n)

  // Horner's method (slower by 50% - 100% because mul is always full order)
  while (n-- > 0) {
    FUN(mul)(acp,c,c);            //                    f^(n)(a_n)*(a-a_0)
    FUN(seti)(c,0,1,ord_coef[n]); // f^(n-1)(a_{n-1}) + f^(n)(a_n)*(a-a_0)
  }
  REL_TMPX(acp);
}

static inline void
fun_taylor (const T *a, T *c, ord_t n, const NUM ord_coef[])
{
  assert(a && c && ord_coef);
  assert(n >= 1); // ord 0 treated outside

  T *acp;
  if (n >= 2) acp = GET_TMPX(c), FUN(copy)(a,acp);

  // n=1
  FUN(scl)(a,ord_coef[1],c);
  FUN(seti)(c,0,0,ord_coef[0]);      // f(a0) + f'(a0)(a-a0)

  // n=2
  if (n >= 2) {
    T *pow = GET_TMPX(c);
    FUN(seti)(acp,0,0,0);            //  a-a0
    FUN(mul)(acp,acp,pow);           // (a-a0)^2
    FUN(acc)(pow,ord_coef[2],c);     // f(a0) + f'(a0)(a-a0) + f"(a0)(a-a0)^2

    // i=3..n
    if (n >= 3) {
      T *tmp = GET_TMPX(c), *t;
      for (ord_t i = 3; i <= n; ++i) {
        FUN(mul)(acp,pow,tmp);
        FUN(acc)(tmp,ord_coef[i],c); // f(a0) + ... + f^(i)(a0)(a-a0)^i
        SWAP(pow,tmp,t);
      }
      if (n & 1) SWAP(pow,tmp,t);    // enforce even number of swaps
      REL_TMPX(tmp);
    }
    REL_TMPX(pow), REL_TMPX(acp);
  }
}

static inline void
sincos_taylor (const T *a, T *s, T *c,
               ord_t n_s, const NUM sin_coef[],
               ord_t n_c, const NUM cos_coef[])
{
  assert(a && s && c && sin_coef && cos_coef);
  assert(n_s >= 1 && n_c >= 1);

  ord_t n = MAX(n_s,n_c);
  T *acp = GET_TMPX(s->mo > c->mo ? s : c); FUN(copy)(a,acp);

  // n=1
  FUN(scl)(acp, sin_coef[1], s); FUN(seti)(s, 0, 0, sin_coef[0]);
  FUN(scl)(acp, cos_coef[1], c); FUN(seti)(c, 0, 0, cos_coef[0]);

  // n=2
  if (n >= 2) {
    T *pow = GET_TMPX(acp);
    FUN(seti)(acp,0,0,0);
    FUN(mul)(acp,acp,pow);
    if (n_s >= 2) FUN(acc)(pow,sin_coef[2],s);
    if (n_c >= 2) FUN(acc)(pow,cos_coef[2],c);

    // i=3..n
    if (n >= 3) {
      T *tmp = GET_TMPX(acp), *t;

      for (ord_t i = 3; i <= n; ++i) {
        FUN(mul)(acp,pow,tmp);
        if (n_s >= i) FUN(acc)(tmp,sin_coef[i],s);
        if (n_c >= i) FUN(acc)(tmp,cos_coef[i],c);
        SWAP(pow,tmp,t);
      }

      if (n & 1) SWAP(pow,tmp,t); // enforce even number of swaps
      REL_TMPX(tmp);
    }
    REL_TMPX(pow);
  }
  REL_TMPX(acp);
}

// Taylor coefs of u(a0+x) for u' = a + b u^2, ord_coef[0] = u(a0) and ord_coef[1] = u'(a0)
// given (a + b u^2 cancels for tanh, coth at large Re(a0) and complex tan, cot at large Im(a0))
static inline void
riccati_coef (NUM ord_coef[], ord_t n, NUM b)
{
  assert(ord_coef && n >= 1);
  for (ord_t o = 1; o < n; ++o) { // (o+1) c_{o+1} = b sum_{k=0}^{o} c_k c_{o-k}
    NUM s = 0;
    FOR(k,o+1) s += ord_coef[k]*ord_coef[o-k];
    ord_coef[o+1] = b*s/(o+1);
  }
}

// Taylor coefs at a0 of sinc(sqrt(z)) and cos(sqrt(z)), s[0] and c[0] given:
//   c_o = -s_{o-1}/(2o),  2 a0 o s_o = c_{o-1} - (2o-1) s_{o-1}
// The forward recurrence is stable for o <= nf only (Bessel recurrence: o <= sqrt|a0| for
// trigonometric a0, o^2 <= sqrt|a0| for hyperbolic a0), above the backward recurrence is
// started from the order m (Miller), from the leading terms of the series if |a0| < m
// or arbitrary values, and matched at nf >= 1.
#define MAG(x) SELECT(fabs(x), fabs(creal(x))+fabs(cimag(x)))

static inline int // order m of the backward start, n if the forward recurrence is used
sincosq_ord (NUM a0, int n, int *nf_)
{
  num_t aa = fabs(a0), re = SELECT(a0, creal(a0)), im = SELECT(0., cimag(a0));
  int   nx = 0, nf;                        // nx = floor(sqrt|a0|)
  if (aa < 64) while ((nx+1)*(nx+1) <= aa) ++nx; else nx = sqrt(aa);
  if (re > 0 && fabs(im) <= re) nf = nx;
  else for (nf = 0; (nf+1)*(nf+1) <= nx; ++nf) ;
  if (nf < 1) nf = 1;                      // order 1 is exact forward
  if (nf >= n || !(aa < 1e6)) { *nf_ = n; return n; }
  int m = MAX(n, nx+1);                    // start error damped by |a0|/(4 o^2) per order
  num_t q = 1e-17;                         // start error of the 2-term series if |a0| < m
  if (aa < m) q *= 48.*(2*m+1)*(2*m+3)*(2*m+5) / (aa*aa*aa);
  for (num_t p = 1; p > q;) ++m, p *= aa, q *= 4.*m*m;
  *nf_ = nf; return m;
}

static inline void // fills s[1..n], c[1..n], work space up to m
sincosq_coef (NUM a0, int n, int nf, int m, NUM s[], NUM c[])
{
  for (int o = 1; o <= nf; ++o) {
    c[o] = -s[o-1] / (2.*o);
    s[o] = (c[o-1] - (2.*o-1)*s[o-1]) / (2.*a0*o);
  }
  if (nf == m) return;

  NUM sf = s[nf], cf = c[nf], a2 = 2*a0;
  if (fabs(a0) < m) {                      // leading terms of the series at order m
    num_t w1 = 1/(2.*m+1), w3 = 1/(2.*m+3), w5 = 1/(2.*m+5);
    c[m] =  1 - 0.5*a0*w1*(1 - 0.25*a0*w3);
    s[m] = (1 - 0.5*a0*w3*(1 - 0.25*a0*w5))*w1;
  } else
  s[m] = 0, c[m] = 1;
  for (int o = m; o > nf; --o) {
    s[o-1] = -2.*o*c[o];
    c[o-1] = o*a2*s[o] + (2.*o-1)*s[o-1];
    if (!(o & 15) && MAG(c[o-1]) > 1e150)  // growth < 1e100 in 16 orders
      for (int k = o-1; k <= m; ++k) s[k] *= 1e-150, c[k] *= 1e-150;
  }
  NUM k = MAG(c[nf]) >= MAG(s[nf]) ? cf/c[nf] : sf/s[nf];
  for (int o = nf+1; o <= n; ++o) s[o] *= k, c[o] *= k;
  s[nf] = sf, c[nf] = cf;
}

// Taylor coefs at a0 of sin(x)/x (hyp=0) or sinh(x)/x (hyp=1), coef[0] given, sa and ca
// the sine and cosine of a0: with t_o the coefs of the sine, a0 q_o + q_{o-1} = t_o is
// stable forward for o <= |a0| and backward above, from the order m where the start
// error is damped below eps (|a0|/(o+1) per order).
static inline void
sinc_coef (NUM a0, NUM sa, NUM ca, log_t hyp, ord_t to, NUM coef[])
{
  num_t aa = fabs(a0), f = 1;
  int   nf = aa < to ? (int)aa : to;
  NUM cyc[4] = { sa, ca, hyp ? sa : -sa, hyp ? ca : -ca };

  for (int o = 1; o <= nf; ++o)
    f /= o, coef[o] = (cyc[o&3]*f - coef[o-1]) / a0;
  if (nf == to) return;

  int m = to;
  for (num_t p = 1; p > 1e-18;) ++m, p *= aa/(m+1.);
  f = 1/mad_num_fact(m+1);                   // 0 beyond 170!
  NUM q = cyc[(m+1)&3]*f;                    // q_m ~ t_{m+1}
  for (int o = m; o > nf; --o) {
    if (o <= to) coef[o] = q;
    f = o < 150 ? f*(o+1) : 1/mad_num_fact(o); // 1/o!
    q = cyc[o&3]*f - a0*q;                   // q_{o-1}
  }
}

// Shift the regular even Maclaurin series for |a0| <= 1e-12.
static inline void
cardinal_coef (NUM a0, int sgn, log_t arc, ord_t to, NUM coef[])
{
  NUM c = 1, a2 = a0*a0;
  for (ord_t o = 0; o <= to; ++o) {
    if (o & 1) coef[o] = sgn*a0*c*(arc ? o*o : 1)/(o+2.);
    else {
      if (o) c = sgn*c*(arc ? SQR(o-1.) : 1)/(o*(o+1.));
      num_t k = o+1.;
      coef[o] = c*(1 + sgn*a2*k*(arc ? k*k : 1)/(2*(o+3.)));
    }
  }
}

// --- public -----------------------------------------------------------------o

void
FUN(taylor_h) (const T *a, ssz_t n, const NUM coef[], T *c)
{
  assert(a && c && coef); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  ensure(n > 0, "invalid number of coefficients (>0 expected)");

  ord_t to = MIN(n-1, c->mo);
  if (!to || FUN(isval)(a)) { FUN(setval)(c,coef[0]); DBGFUN(<-); return; }

  fun_taylor_h(a,c,to,coef);
  DBGFUN(<-);
}

void
FUN(taylor) (const T *a, ssz_t n, const NUM coef[], T *c)
{
  assert(a && c && coef); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  ensure(n > 0, "invalid number of coefficients (>0 expected)");

  ord_t to = MIN(n-1, c->mo);
  if (!to || FUN(isval)(a)) { FUN(setval)(c,coef[0]); DBGFUN(<-); return; }

  fun_taylor(a,c,to,coef);
  DBGFUN(<-);
}

void
FUN(inv) (const T *a, NUM v, T *c) // c = v/a    // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(a0 != 0, "invalid domain inv("FMT")", VAL(a0));

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) {
    FUN(setval)(c,NUMF(div)(v,a0)); DBGFUN(<-); return; }

  NUM ord_coef[to+1];
  ord_coef[0] = NUMF(inv)(a0);
  for (ord_t o = 1; o <= to; ++o)
    ord_coef[o] = -NUMF(div)(ord_coef[o-1],a0);

  fun_taylor(a,c,to,ord_coef);
  if (v != 1) FUN(scl)(c,v,c);
  DBGFUN(<-);
}

void // v/sqrt(a)
FUN(invsqrt) (const T *a, NUM v, T *c)           // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(a0 > 0, a0 != 0), "invalid domain invsqrt("FMT")", VAL(a0));

  NUM _a0 = NUMF(inv)(a0);
  NUM  f0 = NUMF(inv)(sqrt(a0));
  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,v*f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1];
  ord_coef[0] = f0;
  for (ord_t o = 1; o <= to; ++o)
    ord_coef[o] = -ord_coef[o-1] * _a0 / (2.*o) * (2.*o-1);

  fun_taylor(a,c,to,ord_coef);
  if (v != 1) FUN(scl)(c,v,c);
  DBGFUN(<-);
}

void
FUN(sqrt) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(a0 > 0, a0 != 0), "invalid domain sqrt("FMT")", VAL(a0));
  NUM f0 = sqrt(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM _a0 = NUMF(inv)(a0);
  NUM ord_coef[to+1];
  ord_coef[0] = f0;
  for (ord_t o = 1; o <= to; ++o)
    ord_coef[o] = -ord_coef[o-1] * _a0 / (2.*o) * (2.*o-3);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(exp) (const T *a, T *c)                      // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM f0 = exp(a->coef[0]);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1];
  ord_coef[0] = f0;
  for (ord_t o = 1; o <= to; ++o)
    ord_coef[o] = ord_coef[o-1] / o;

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(log) (const T *a, T *c)                      // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(a0 > 0, a0 != 0), "invalid domain log("FMT")", VAL(a0));
  NUM f0 = log(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM _a0 = NUMF(inv)(a0);
  NUM ord_coef[to+1];
  ord_coef[0] = f0;
  ord_coef[1] = _a0;
  for (ord_t o = 2; o <= to; ++o)
    ord_coef[o] = -ord_coef[o-1] * _a0 / o * (o-1.);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(pow) (const T *a, const T *b, T *c)          // checked for real and complex
{
  assert(a && b && c); DBGFUN(->);
  T *t = GET_TMPX(c);
  FUN(log)(a,t);
  FUN(mul)(b,t,c);
  FUN(exp)(c,c);
  REL_TMPX(t); DBGFUN(<-);
}

void
FUN(pown) (const T *a, NUM v, T *c)              // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  T *t = GET_TMPX(c);
  FUN(log)(a,t);
  FUN(scl)(t,v,c);
  FUN(exp)(c,c);
  REL_TMPX(t); DBGFUN(<-);
}

void
FUN(sincos) (const T *a, T *s, T *c)             // checked for real and complex
{
  assert(a && s && c); DBGFUN(->);
  ensure(IS_COMPAT(a,s,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], sa = sin(a0), ca = cos(a0);

  if (a->hi == 0) {
    FUN(setval)(s, sa);
    FUN(setval)(c, ca);
    DBGFUN(<-); return;
  }

  ord_t sto = s->mo, cto = c->mo;
  if (!sto || !cto) {
    if (!sto) FUN(setval)(s, sa);
    else      FUN(sin)(a, s);
    if (!cto) FUN(setval)(c, ca);
    else      FUN(cos)(a, c);
    DBGFUN(<-); return;
  }

  // ord 0, 1
  NUM sin_coef[sto+1], cos_coef[cto+1];
  sin_coef[0] = sa;  cos_coef[0] =  ca;
  sin_coef[1] = ca;  cos_coef[1] = -sa;

  // ords 2..to
  for (ord_t o = 2; o <= sto; ++o )
    sin_coef[o] = -sin_coef[o-2] / (o*(o-1.));
  for (ord_t o = 2; o <= cto; ++o )
    cos_coef[o] = -cos_coef[o-2] / (o*(o-1.));

  sincos_taylor(a,s,c, sto,sin_coef, cto,cos_coef);
  DBGFUN(<-);
}

void // sinc(sqrt(x)) and cos(sqrt(x))
FUN(sincosq) (const T *a, T *s, T *c)
{
  assert(a && s && c); DBGFUN(->);
  ensure(IS_COMPAT(a,s,c), "incompatibles GTPSA (descriptors differ)");

  NUM a0 = a->coef[0], sa = NUMF(sincrt)(a0), ca = NUMF(cosrt)(a0);

  if (a->hi == 0) {
    FUN(setval)(s, sa);
    FUN(setval)(c, ca);
    DBGFUN(<-); return;
  }

  T *ts = s, *tc = c;
  ord_t sto = s->mo, cto = c->mo;
  if (!sto || !cto) {
    if (!sto && !cto) {
      FUN(setval)(s, sa);
      FUN(setval)(c, ca);
      DBGFUN(<-); return;
    }
    if (!sto) ts = GET_TMPX(s), sto = 1;
    if (!cto) tc = GET_TMPX(c), cto = 1;
  }

  int nf = MAX(sto,cto), m = nf;
  if (fabs(a0) >= 0.75) m = sincosq_ord(a0, m, &nf);
  NUM sin_coef[m+1], cos_coef[m+1];

  if (a0 == 0) {
    sin_coef[0] = 1, cos_coef[0] = 1;

    for (ord_t o = 1; o <= sto; ++o)
      sin_coef[o] = -sin_coef[o-1] / ((2.*o+1)*(2.*o));

    for (ord_t o = 1; o <= cto; ++o)
      cos_coef[o] = -cos_coef[o-1] / ((2.*o)*(2.*o-1));
  } else
  if (fabs(a0) < 0.75) {
    NUM c0 = 1, s0 = 1;

    for (ord_t o = 0; o <= cto; ++o) {
      if (o) c0 = -c0 / ((2.*o)*(2.*o-1));

      NUM v = c0, t = c0;
      for (int j = 1; j < 100; ++j) {
        num_t n = o+j;
        t *= -a0*n / ((2*n)*(2*n-1)*j);
        v += t;
        if (fabs(t) <= fabs(v)*4*DBL_EPSILON) break;
      }
      cos_coef[o] = v;
    }
    for (ord_t o = 0; o <= sto; ++o) {
      if (o) s0 = -s0 / ((2.*o+1)*(2.*o));

      NUM v = s0, t = s0;
      for (int j = 1; j < 100; ++j) {
        num_t n = o+j;
        t *= -a0*n / ((2*n)*(2*n+1)*j);
        v += t;
        if (fabs(t) <= fabs(v)*4*DBL_EPSILON) break;
      }
      sin_coef[o] = v;
    }
    cos_coef[0] = ca, sin_coef[0] = sa;
  }
  else {
    sin_coef[0] = sa, cos_coef[0] = ca;
    sincosq_coef(a0, MAX(sto,cto), nf, m, sin_coef, cos_coef);
  }

  sincos_taylor(a,ts,tc, sto,sin_coef, cto,cos_coef);
  if (ts != s) FUN(setval)(s, sa), REL_TMPX(ts);
  if (tc != c) FUN(setval)(c, ca), REL_TMPX(tc);
  DBGFUN(<-);
}

void // (sinc(sqrt(x))-1)/x and (cos(sqrt(x))-1)/x
FUN(sincosmq) (const T *a, T *s, T *c)
{
  assert(a && s && c); DBGFUN(->);
  ensure(IS_COMPAT(a,s,c), "incompatibles GTPSA (descriptors differ)");

  NUM a0 = a->coef[0], sa = NUMF(sincmrt)(a0), ca = NUMF(cosmrt)(a0);

  if (a->hi == 0) {
    FUN(setval)(s, sa);
    FUN(setval)(c, ca);
    DBGFUN(<-); return;
  }

  T *ts = s, *tc = c;
  ord_t sto = s->mo, cto = c->mo;
  if (!sto || !cto) {
    if (!sto && !cto) {
      FUN(setval)(s, sa);
      FUN(setval)(c, ca);
      DBGFUN(<-); return;
    }
    if (!sto) ts = GET_TMPX(s), sto = 1;
    if (!cto) tc = GET_TMPX(c), cto = 1;
  }

  NUM sin_coef[sto+1], cos_coef[cto+1];

  if (a0 == 0) {
    sin_coef[0] = -1./6, cos_coef[0] = -1./2;

    for (ord_t o = 1; o <= sto; ++o)
      sin_coef[o] = -sin_coef[o-1] / ((2.*o+3)*(2.*o+2));

    for (ord_t o = 1; o <= cto; ++o)
      cos_coef[o] = -cos_coef[o-1] / ((2.*o+2)*(2.*o+1));
  } else
  if (fabs(a0) < 0.75) {
    NUM c0 = -1./2, s0 = -1./6;

    for (ord_t o = 0; o <= cto; ++o) {
      if (o) c0 = -c0 / ((2.*o+2)*(2.*o+1));

      NUM v = c0, t = c0;
      for (int j = 1; j < 100; ++j) {
        num_t n = o+j;
        t *= -a0*n / ((2*n+2)*(2*n+1)*j);
        v += t;
        if (fabs(t) <= fabs(v)*4*DBL_EPSILON) break;
      }
      cos_coef[o] = v;
    }

    for (ord_t o = 0; o <= sto; ++o) {
      if (o) s0 = -s0 / ((2.*o+3)*(2.*o+2));

      NUM v = s0, t = s0;
      for (int j = 1; j < 100; ++j) {
        num_t n = o+j;
        t *= -a0*n / ((2*n+3)*(2*n+2)*j);
        v += t;
        if (fabs(t) <= fabs(v)*4*DBL_EPSILON) break;
      }
      sin_coef[o] = v;
    }
    cos_coef[0] = ca, sin_coef[0] = sa;
  }
  else if (fabs(a0) < 1e6) {
    // z fm = f-1 with f the coefs of sincosq: a0 fm_o + fm_{o-1} = f_o is stable forward
    // for o <= sqrt|a0|/2 and backward above, started beyond sqrt|a0|; the forward
    // recurrence below is kept for huge |a0| only
    num_t aa = fabs(a0);
    int to = MAX(sto,cto), nx = sqrt(aa), n1 = MIN(to, nx/2), nf, m;
    m = sincosq_ord(a0, n1 == to ? to : MAX(to,nx)+1, &nf);
    NUM sq[m+1], cq[m+1], sv = sa, cv = ca;
    sq[0] = 1 + a0*sa, cq[0] = 1 + a0*ca;
    sincosq_coef(a0, m, nf, m, sq, cq);

    sin_coef[0] = sa, cos_coef[0] = ca;
    for (int o = 1; o <= n1; ++o) {
      sv = (sq[o] - sv) / a0, cv = (cq[o] - cv) / a0;
      if (o <= sto) sin_coef[o] = sv;
      if (o <= cto) cos_coef[o] = cv;
    }
    if (n1 < to) {
      sv = sq[m], cv = cq[m];              // fm_{m-1} ~ f_m
      for (int o = m-1; o > n1; --o) {
        if (o <= sto) sin_coef[o] = sv;
        if (o <= cto) cos_coef[o] = cv;
        sv = sq[o] - a0*sv, cv = cq[o] - a0*cv;
      }
    }
  }
  else {
    NUM cv = (-0.5*(1 + a0*sa) - ca) / a0;
    NUM sv = (ca - 3*sa) / (2*a0);
    NUM sp = sa;

    sin_coef[0] = sa, cos_coef[0] = ca;
    if (1 <= cto) cos_coef[1] = cv;
    if (1 <= sto) sin_coef[1] = sv;

    ord_t to = MAX(sto,cto);
    for (ord_t o = 2; o <= to; ++o) {
      NUM cv1 = (-0.5*(a0*sv + sp) - o*cv) / (a0*o);
      NUM sv1 = (cv - (2*o+1)*sv) / (2*a0*o);
      if (o <= cto) cos_coef[o] = cv1;
      if (o <= sto) sin_coef[o] = sv1;
      sp = sv, cv = cv1, sv = sv1;
    }
  }

  sincos_taylor(a,ts,tc, sto,sin_coef, cto,cos_coef);
  if (ts != s) FUN(setval)(s, sa), REL_TMPX(ts);
  if (tc != c) FUN(setval)(c, ca), REL_TMPX(tc);
  DBGFUN(<-);
}

void // sinh(sqrt(x))/sqrt(x) and cosh(sqrt(x))
FUN(sincoshq) (const T *a, T *s, T *c)
{
  assert(a && s && c); DBGFUN(->);
  ensure(IS_COMPAT(a,s,c), "incompatibles GTPSA (descriptors differ)");

  T *t = GET_TMPX(s->mo > c->mo ? s : c);
  FUN(scl)(a,-1,t);
  FUN(sincosq)(t,s,c);
  REL_TMPX(t);
  DBGFUN(<-);
}

void // (sinh(sqrt(x))/sqrt(x)-1)/x and (cosh(sqrt(x))-1)/x
FUN(sincoshmq) (const T *a, T *s, T *c)
{
  assert(a && s && c); DBGFUN(->);
  ensure(IS_COMPAT(a,s,c), "incompatibles GTPSA (descriptors differ)");

  T *t = GET_TMPX(s->mo > c->mo ? s : c);
  FUN(scl)(a,-1,t);
  FUN(sincosmq)(t,s,c);
  FUN(scl)(s,-1,s);
  FUN(scl)(c,-1,c);
  REL_TMPX(t);
  DBGFUN(<-);
}

void
FUN(sin) (const T *a, T *c)                      // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], f0 = sin(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1];
  ord_coef[0] = f0;
  ord_coef[1] = cos(a0);
  for (ord_t o = 2; o <= to; ++o)
    ord_coef[o] = -ord_coef[o-2] / (o*(o-1.));

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(cos) (const T *a, T *c)                      // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], f0 = cos(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1];
  ord_coef[0] = f0;
  ord_coef[1] = -sin(a0);
  for (ord_t o = 2; o <= to; ++o)
    ord_coef[o] = -ord_coef[o-2] / (o*(o-1.));

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(tan) (const T *a, T *c)                      // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], ca = cos(a0);
  ensure(ca != 0, "invalid domain tan("FMT")", VAL(a0));
  NUM f0 = tan(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  // tan' = 1 + tan^2 = 1/cos^2 (1 + tan^2 cancels for complex tan near +-i)
  NUM ord_coef[to+1], f2 = f0*f0, f1 = SELECT(1 + f2, 1/(ca*ca));

  if (to > MANUAL_EXPANSION_ORD) {
    ord_coef[0] = f0, ord_coef[1] = f1;
    riccati_coef(ord_coef,to, 1);
    fun_taylor(a,c,to,ord_coef);
    DBGFUN(<-); return;
  }

  switch(to) {
  case 6: ord_coef[6] = f0*f1*(17./45 + f2*(4./3 + f2)); /* FALLTHRU */
  case 5: ord_coef[5] =    f1*(2./15  + f2*(1    + f2)); /* FALLTHRU */
  case 4: ord_coef[4] = f0*f1*(2./3   + f2);             /* FALLTHRU */
  case 3: ord_coef[3] =    f1*(1./3   + f2);             /* FALLTHRU */
  case 2: ord_coef[2] = f0*f1;                           /* FALLTHRU */
  case 1: ord_coef[1] =    f1;                           /* FALLTHRU */
  case 0: ord_coef[0] = f0;                              break;
  assert(!"unexpected missing coefficients");
  }

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(cot) (const T *a, T *c)                      // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], sa = sin(a0);
  ensure(sa != 0, "invalid domain cot("FMT")", VAL(a0));
  NUM f0 = NUMF(inv)(tan(a0));

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  // cot' = -(1 + cot^2) = -1/sin^2 (1 + cot^2 cancels for complex cot near +-i)
  NUM ord_coef[to+1], f2 = f0*f0, f1 = SELECT(-1 - f2, -1/(sa*sa));

  if (to > MANUAL_EXPANSION_ORD) {
    ord_coef[0] = f0, ord_coef[1] = f1;
    riccati_coef(ord_coef,to, -1);
    fun_taylor(a,c,to,ord_coef);
    DBGFUN(<-); return;
  }

  switch(to) {
  case 6: ord_coef[6] = -f0*f1*(17./45 + f2*(4./3 + f2)); /* FALLTHRU */
  case 5: ord_coef[5] =     f1*(2./15  + f2*(1    + f2)); /* FALLTHRU */
  case 4: ord_coef[4] = -f0*f1*(2./3   + f2);             /* FALLTHRU */
  case 3: ord_coef[3] =     f1*(1./3   + f2);             /* FALLTHRU */
  case 2: ord_coef[2] = -f0*f1;                           /* FALLTHRU */
  case 1: ord_coef[1] =     f1;                           /* FALLTHRU */
  case 0: ord_coef[0] =  f0;                              break;
  assert(!"unexpected missing coefficients");
  }

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(sinc) (const T *a, T *c)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");

  NUM a0 = a->coef[0];
  NUM f0 = NUMF(sinc)(a0);
  ord_t to = c->mo;

  if (!to || FUN(isval)(a)) {
    FUN(setval)(c,f0); DBGFUN(<-); return;
  }

  NUM ord_coef[to+1];

  if (fabs(a0) > 1e-12) { // sinc(x), |x| > 1e-12
    ord_coef[0] = f0;
    sinc_coef(a0, sin(a0), cos(a0), FALSE, to, ord_coef);
  } else { // sinc(x), |x| <= 1e-12
    cardinal_coef(a0,-1,FALSE,to,ord_coef);
    ord_coef[0] = f0;
  }

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(sincosh) (const T *a, T *sh, T *ch)          // checked for real and complex
{
  assert(a && sh && ch); DBGFUN(->);
  ensure(IS_COMPAT(a,sh,ch), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], sa = sinh(a0), ca = cosh(a0);

  if (a->hi == 0) {
    FUN(setval)(sh, sa);
    FUN(setval)(ch, ca);
    DBGFUN(<-); return;
  }

  ord_t sto = sh->mo, cto = ch->mo;
  if (!sto || !cto) {
    if (!sto) FUN(setval)(sh, sa);
    else      FUN(sinh)(a,sh);
    if (!cto) FUN(setval)(ch, ca);
    else      FUN(cosh)(a,ch);
    DBGFUN(<-); return;
  }

  // ord 0, 1
  NUM sin_coef[sto+1], cos_coef[cto+1];
  sin_coef[0] = sa;  cos_coef[0] = ca;
  sin_coef[1] = ca;  cos_coef[1] = sa;

  // ords 2..to
  for (ord_t o = 2; o <= sto; ++o)
    sin_coef[o] = sin_coef[o-2] / (o*(o-1.));
  for (ord_t o = 2; o <= cto; ++o)
    cos_coef[o] = cos_coef[o-2] / (o*(o-1.));

  sincos_taylor(a,sh,ch, sto,sin_coef, cto,cos_coef);
  DBGFUN(<-);
}

void
FUN(sinh) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], f0 = sinh(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1];
  ord_coef[0] = f0;
  ord_coef[1] = cosh(a0);
  for (ord_t o = 2; o <= to; ++o)
    ord_coef[o] = ord_coef[o-2] / (o*(o-1.));

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(cosh) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], f0 = cosh(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1];
  ord_coef[0] = f0;
  ord_coef[1] = sinh(a0);
  for (ord_t o = 2; o <= to; ++o)
    ord_coef[o] = ord_coef[o-2] / (o*(o-1.));

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(tanh) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], f0, f1;
  num_t ra = SELECT(a0, creal(a0));
  ord_t to = c->mo;

  // tanh' = 1 - tanh^2 cancels at large |Re(a0)|: with e = exp(-2|a0|),
  // tanh = (1-e)/(1+e), tanh' = 1/cosh^2 = 4e/(1+e)^2
  if (!to || FUN(isval)(a) || fabs(ra) <= 2) f0 = tanh(a0), f1 = 1 - f0*f0;
  else {
    num_t sg = ra < 0 ? -1 : 1;
    NUM e = exp(-2*sg*a0), d = 1/(1+e);
    f0 = sg*(1-e)*d, f1 = 4*e*d*d;
  }
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], f2 = f0*f0;

  if (to > MANUAL_EXPANSION_ORD) {
    ord_coef[0] = f0, ord_coef[1] = f1;
    riccati_coef(ord_coef,to, -1);
    fun_taylor(a,c,to,ord_coef);
    DBGFUN(<-); return;
  }

  switch(to) {
  case 6: ord_coef[6] = -f0*f1*(17./45 - f2*(4./3 - f2)); /* FALLTHRU */
  case 5: ord_coef[5] =     f1*(2./15  - f2*(1    - f2)); /* FALLTHRU */
  case 4: ord_coef[4] =  f0*f1*(2./3   - f2);             /* FALLTHRU */
  case 3: ord_coef[3] =    -f1*(1./3   - f2);             /* FALLTHRU */
  case 2: ord_coef[2] = -f0*f1;                           /* FALLTHRU */
  case 1: ord_coef[1] =     f1;                           /* FALLTHRU */
  case 0: ord_coef[0] =  f0;                              break;
  assert(!"unexpected missing coefficients");
  }

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(coth) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0], f0, f1;
  num_t ra = SELECT(a0, creal(a0));
  ord_t to = c->mo;

  // coth' = 1 - coth^2 cancels at large |Re(a0)|: with e = exp(-2|a0|),
  // coth = (1+e)/(1-e), coth' = -1/sinh^2 = -4e/(1-e)^2
  if (!to || FUN(isval)(a) || fabs(ra) <= 2) {
    f0 = tanh(a0);
    ensure(f0 != 0, "invalid domain coth("FMT")", VAL(a0));
    f0 = NUMF(inv)(f0), f1 = 1 - f0*f0;
  } else {
    num_t sg = ra < 0 ? -1 : 1;
    NUM e = exp(-2*sg*a0), d = 1/(1-e);
    f0 = sg*(1+e)*d, f1 = -4*e*d*d;
  }
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], f2 = f0*f0;

  if (to > MANUAL_EXPANSION_ORD) {
    ord_coef[0] = f0, ord_coef[1] = f1;
    riccati_coef(ord_coef,to, -1);
    fun_taylor(a,c,to,ord_coef);
    DBGFUN(<-); return;
  }

  switch(to) {
  case 6: ord_coef[6] = -f0*f1*(17./45 - f2*(4./3 - f2)); /* FALLTHRU */
  case 5: ord_coef[5] =     f1*(2./15  - f2*(1    - f2)); /* FALLTHRU */
  case 4: ord_coef[4] =  f0*f1*(2./3   - f2);             /* FALLTHRU */
  case 3: ord_coef[3] =    -f1*(1./3   - f2);             /* FALLTHRU */
  case 2: ord_coef[2] = -f0*f1;                           /* FALLTHRU */
  case 1: ord_coef[1] =     f1;                           /* FALLTHRU */
  case 0: ord_coef[0] =  f0;                              break;
  assert(!"unexpected missing coefficients");
  }

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(sinhc) (const T *a, T *c)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");

  NUM a0 = a->coef[0];
  NUM f0 = NUMF(sinhc)(a0);
  ord_t to = c->mo;

  if (!to || FUN(isval)(a)) {
    FUN(setval)(c,f0); DBGFUN(<-); return;
  }

  NUM ord_coef[to+1];
  if (fabs(a0) >= 1) { // sinhc(x), |x| >= 1
    ord_coef[0] = f0;
    sinc_coef(a0, sinh(a0), cosh(a0), TRUE, to, ord_coef);
  } else
  if (fabs(a0) > 1e-12) { // sinhc(x), 1e-12 < |x| < 1
    // c_o = sum_{2k>=o} binom(2k,o) x^(2k-o) / (2k+1)!, no cancellation for real x
    NUM a2 = a0*a0;
    for (ord_t o = 0; o <= to; ++o) {
      NUM t = (o & 1) ? (o+1)*a0 / mad_num_fact(o+2) : 1 / mad_num_fact(o+1), s = t;
      for (int m = o + (o & 1), n = 0; n < 200; m += 2, ++n) {
        t *= (m+1.)*a2 / ((m+2.-o)*(m+1.-o)*(m+3.));
        s += t;
        if (fabs(t) <= 1e-18*fabs(s)) break;
      }
      ord_coef[o] = s;
    }
    ord_coef[0] = f0;
  } else { // sinhc(x), |x| <= 1e-12
    cardinal_coef(a0,1,FALSE,to,ord_coef);
    ord_coef[0] = f0;
  }

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(asin) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(fabs(a0) < 1, a0 != 1 && a0 != -1), "invalid domain asin("FMT")", VAL(a0));
  NUM f0 = asin(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, q = (1-a0)*(1+a0), // no cancellation near +-1
      f1 = 1/sqrt(q), f2 = f1*f1, f4 = f2*f2;
  // fill orders <= MANUAL_EXPANSION_ORD
  switch(MIN(to, MANUAL_EXPANSION_ORD)) {
  case 6: ord_coef[6] = a0*(5./16 + a2*(5./6 + 1./6*a2)) *f4*f4*f2*f1; /* FALLTHRU */
  case 5: ord_coef[5] = (3./40 + a2*(3./5 + 1./5*a2)) *f4*f4*f1;       /* FALLTHRU */
  case 4: ord_coef[4] = a0*(3./8 + 1./4*a2) *f4*f2*f1;                 /* FALLTHRU */
  case 3: ord_coef[3] = (1./6 + 1./3*a2) *f4*f1;                       /* FALLTHRU */
  case 2: ord_coef[2] = a0*(1./2) *f2*f1;                              /* FALLTHRU */
  case 1: ord_coef[1] = f1;                                            /* FALLTHRU */
  case 0: ord_coef[0] = f0;                                            break;
  assert(!"unexpected missing coefficients");
  }
  // (1-x*x) f'' = x f', using normalized Taylor coefficients
  for (ord_t o = 1+MANUAL_EXPANSION_ORD; o <= to; ++o)
    ord_coef[o] = ((2.*o-3)*a0*ord_coef[o-1] +
                   (o-2.)*(o-2)/(o-1)*ord_coef[o-2]) / (o*q);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(acos) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(fabs(a0) < 1, a0 != 1 && a0 != -1), "invalid domain acos("FMT")", VAL(a0));
  NUM f0 = acos(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, q = (1-a0)*(1+a0), // no cancellation near +-1
      f1 = -1/sqrt(q), f2 = f1*f1, f4 = f2*f2;
  // fill orders <= MANUAL_EXPANSION_ORD
  switch(MIN(to, MANUAL_EXPANSION_ORD)) {
  case 6: ord_coef[6] = a0*(5./16 + a2*(5./6 + 1./6*a2)) *f4*f4*f2*f1; /* FALLTHRU */
  case 5: ord_coef[5] = (3./40 + a2*(3./5 + 1./5*a2)) *f4*f4*f1;       /* FALLTHRU */
  case 4: ord_coef[4] = a0*(3./8 + 1./4*a2) *f4*f2*f1;                 /* FALLTHRU */
  case 3: ord_coef[3] = (1./6 + 1./3*a2) *f4*f1;                       /* FALLTHRU */
  case 2: ord_coef[2] = a0*(1./2) *f2*f1;                              /* FALLTHRU */
  case 1: ord_coef[1] = f1;                                            /* FALLTHRU */
  case 0: ord_coef[0] = f0;                                            break;
  assert(!"unexpected missing coefficients");
  }
  // (1-x*x) f'' = x f', using normalized Taylor coefficients
  for (ord_t o = 1+MANUAL_EXPANSION_ORD; o <= to; ++o)
    ord_coef[o] = ((2.*o-3)*a0*ord_coef[o-1] +
                   (o-2.)*(o-2)/(o-1)*ord_coef[o-2]) / (o*q);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(atan) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(1, a0 != I && a0 != -I), "invalid domain atan("FMT")", VAL(a0));
  NUM f0 = atan(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, q = SELECT(1+a2, (a0+I)*(a0-I)), // no cancellation near +-i
      f1 = 1/q, f2 = f1*f1, f4 = f2*f2;
  // fill orders <= MANUAL_EXPANSION_ORD
  switch(MIN(to, MANUAL_EXPANSION_ORD)) {
  case 6: ord_coef[6] = -a0*(1 + a2*(-10./3 + a2)) *f4*f2; /* FALLTHRU */
  case 5: ord_coef[5] = (1./5 + a2*(-2 + a2)) *f4*f1;      /* FALLTHRU */
  case 4: ord_coef[4] = -a0*(-1 + a2) *f4;                 /* FALLTHRU */
  case 3: ord_coef[3] = (-1./3 + a2) *f2*f1;               /* FALLTHRU */
  case 2: ord_coef[2] = -a0 *f2;                           /* FALLTHRU */
  case 1: ord_coef[1] = f1;                                /* FALLTHRU */
  case 0: ord_coef[0] = f0;                                break;
  assert(!"unexpected missing coefficients");
  }
  // (1+x*x) f' = +-1, using normalized Taylor coefficients
  for (ord_t o = 1+MANUAL_EXPANSION_ORD; o <= to; ++o)
    ord_coef[o] = -(2*(o-1.)*a0*ord_coef[o-1] + (o-2.)*ord_coef[o-2]) / (o*q);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(acot) (const T *a, T *c)                     // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(a0 != 0, a0 != 0 && a0 != I && a0 != -I), "invalid domain acot("FMT")", VAL(a0));

  NUM f0 = atan(NUMF(inv)(a0));
  ord_t to = c->mo;

  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, q = SELECT(1+a2, (a0+I)*(a0-I)), // no cancellation near +-i
      f1 = -1/q, f2 = f1*f1, f4 = f2*f2;
  // fill orders <= MANUAL_EXPANSION_ORD
  switch(MIN(to, MANUAL_EXPANSION_ORD)) {
  case 6: ord_coef[6] = a0*(1 + a2*(-10./3 + a2)) *f4*f2; /* FALLTHRU */
  case 5: ord_coef[5] = (1./5 + a2*(-2 + a2)) *f4*f1;     /* FALLTHRU */
  case 4: ord_coef[4] = a0*(-1 + a2) *f4;                 /* FALLTHRU */
  case 3: ord_coef[3] = (-1./3 + a2) *f2*f1;              /* FALLTHRU */
  case 2: ord_coef[2] = a0 *f2;                           /* FALLTHRU */
  case 1: ord_coef[1] = f1;                               /* FALLTHRU */
  case 0: ord_coef[0] = f0;                               break;
  assert(!"unexpected missing coefficients");
  }
  // (1+x*x) f' = +-1, using normalized Taylor coefficients
  for (ord_t o = 1+MANUAL_EXPANSION_ORD; o <= to; ++o)
    ord_coef[o] = -(2*(o-1.)*a0*ord_coef[o-1] + (o-2.)*ord_coef[o-2]) / (o*q);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

// (x*f(x))' = 1/sqrt(1+s*x*x), s=-1 for asinc, +1 for asinhc.
// Backward substitution avoids cancellation in the shifted power series.
static log_t
asinc_coef (NUM a0, int s, ord_t to, NUM coef[])
{
  NUM q = 1+s*a0*a0;
  num_t radius = s < 0 ? MIN(fabs(a0-1),fabs(a0+1))
                       : SELECT(sqrt(1+a0*a0), MIN(fabs(a0-I),fabs(a0+I)));
  if (to <= MANUAL_EXPANSION_ORD || fabs(a0) > 0.7*radius) return FALSE;

  // The omitted tail is damped by at least 0.7^128 < 2e-20.
  int n = to+128;
  NUM g[n+1], v = 0;
  g[0] = 1/sqrt(q);
  g[1] = -s*a0*g[0]/q;
  for (int i = 2; i <= n; ++i)
    g[i] = -s*((2.*i-1)*a0*g[i-1] + (i-1.)*g[i-2])/(i*q);
  for (int i = n; i >= 0; --i) {
    v = g[i]/(i+1.) - a0*v;
    if (i <= to) coef[i] = v;
  }
  return TRUE;
}

void
FUN(asinc) (const T *a, T *c)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");

  NUM a0 = a->coef[0];
  NUM f0 = NUMF(asinc)(a0);
  ord_t to = c->mo;

  if (!to || FUN(isval)(a)) {
    FUN(setval)(c,f0); DBGFUN(<-); return;
  }

  if (fabs(a0) > 0.58) { // asinc(x), |x| > 0.58
    T *t = GET_TMPX(c);
    FUN(asin)(a,t);
    FUN(div)(t,a,c);
    FUN(seti)(c,0,0,f0); // scalar part not very accurate
    REL_TMPX(t); DBGFUN(<-); return;
  }

  NUM ord_coef[to+1];

  if (fabs(a0) > 1e-12 && asinc_coef(a0,-1,to,ord_coef)) {
    ord_coef[0] = f0;
  } else if (fabs(a0) > 1e-12) { // asinc(x), 1e-12 < |x| <= 0.58
    FOR(i,to+1) ord_coef[i] = 0;

    enum { ord = DESC_MAX_ORD+1 };
    num_t tmp_coef[ord+1];
    tmp_coef[0] = 1./6;
    FOR(i,1,ord+1) tmp_coef[i] = tmp_coef[i-1] * SQR(2*i+1.)/(i*(4*i+6.));

    for (ord_t o = 1; o <= to; o += 2) {
      NUM a0pi = 1, dc1, dc2;
      // Normalize before summation to avoid growing factorial intermediates.
      if (o > 1) FOR(i,ord+1)
        tmp_coef[i] *= CUB(2.*i+o) / ((2*i+o+2)*o*(o+1.));
      FOR(i,ord+1) {
        ord_coef [ o          ] += (dc1=a0*SQR(a0pi)*tmp_coef[i]*(  o+1));
        ord_coef [(o+1)%(to+1)] += (dc2=   SQR(a0pi)*tmp_coef[i]*(2*i+1));
        if (fabs(dc1)/fabs(ord_coef[o])            < SQR(DBL_EPSILON) &&
            fabs(dc2)/fabs(ord_coef[(o+1)%(to+1)]) < SQR(DBL_EPSILON)) {
          if (DBG_SERIES)
            printf("asinc: i=%d, o=%d, to=%d, |a0|=%.16e, |dc|=%.16e\n",
                           i, o, to, fabs(a0), MAX(fabs(dc1),fabs(dc2)));
          break;
        } else if (i == ord) {
          if (DBG_SERIES)
            printf("asinc: i=%d, o=%d, to=%d, |a0|=%.16e, |dc|=%.16e\n",
                           i, o, to, fabs(a0), MAX(fabs(dc1),fabs(dc2)));
          trace(1, "asinc did not converge after %d iterations", i);
        }
        a0pi *= a0;
      }
    }
    ord_coef[0] = f0;
  } else { // asinc(x), |x| <= 1e-12
    cardinal_coef(a0,1,TRUE,to,ord_coef);
    ord_coef[0] = f0;
  }

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(asinh) (const T *a, T *c)                    // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(1, a0 != I && a0 != -I), "invalid domain asinh("FMT")", VAL(a0));
  NUM f0 = asinh(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, q = SELECT(1+a2, (a0+I)*(a0-I)), // no cancellation near +-i
      f1 = 1/sqrt(q), f2 = f1*f1, f4 = f2*f2;
  // fill orders <= MANUAL_EXPANSION_ORD
  switch(MIN(to, MANUAL_EXPANSION_ORD)) {
  case 6: ord_coef[6] = a0*(-5./16 + a2*(5./6 - 1./6*a2)) *f4*f4*f2*f1; /* FALLTHRU */
  case 5: ord_coef[5] = (3./40 + a2*(-3./5 + 1./5*a2)) *f4*f4*f1;       /* FALLTHRU */
  case 4: ord_coef[4] = a0*(3./8 - 1./4*a2) *f4*f2*f1;                  /* FALLTHRU */
  case 3: ord_coef[3] = (-1./6 + 1./3*a2) *f4*f1;                       /* FALLTHRU */
  case 2: ord_coef[2] = a0*(-1./2) *f2*f1;                              /* FALLTHRU */
  case 1: ord_coef[1] = f1;                                             /* FALLTHRU */
  case 0: ord_coef[0] = f0;                                             break;
  assert(!"unexpected missing coefficients");
  }
  // (1+x*x) f'' = -x f', using normalized Taylor coefficients
  for (ord_t o = 1+MANUAL_EXPANSION_ORD; o <= to; ++o)
    ord_coef[o] = -((2.*o-3)*a0*ord_coef[o-1] +
                    (o-2.)*(o-2)/(o-1)*ord_coef[o-2]) / (o*q);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(acosh) (const T *a, T *c)                    // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(a0 > 1, a0 != 1 && a0 != -1), "invalid domain acosh("FMT")", VAL(a0));
  NUM f0 = acosh(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, q = (a0-1)*(a0+1),
      f1 = SELECT(1/sqrt(q), 1/(sqrt(a0-1)*sqrt(a0+1))), f2 = f1*f1, f4 = f2*f2;

  // fill orders <= MANUAL_EXPANSION_ORD
  switch(MIN(to, MANUAL_EXPANSION_ORD)) {
  case 6: ord_coef[6] = -a0*(5./16 + a2*(5./6 + 1./6*a2)) *f4*f4*f2*f1; /* FALLTHRU */
  case 5: ord_coef[5] = (3./40 + a2*(3./5 + 1./5*a2)) *f4*f4*f1;        /* FALLTHRU */
  case 4: ord_coef[4] = -a0*(3./8 + 1./4*a2) *f4*f2*f1;                 /* FALLTHRU */
  case 3: ord_coef[3] = (1./6 + 1./3*a2) *f4*f1;                        /* FALLTHRU */
  case 2: ord_coef[2] = -a0*(1./2) *f2*f1;                              /* FALLTHRU */
  case 1: ord_coef[1] = f1;                                             /* FALLTHRU */
  case 0: ord_coef[0] = f0;                                             break;
  assert(!"unexpected missing coefficients");
  }
  // (x*x-1) f'' + x f' = 0, using normalized Taylor coefficients
  for (ord_t o = 1+MANUAL_EXPANSION_ORD; o <= to; ++o)
    ord_coef[o] = -((2.*o-3)*a0*ord_coef[o-1] +
                   (o-2.)*(o-2)/(o-1)*ord_coef[o-2]) / (o*q);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(atanh) (const T *a, T *c)                    // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(fabs(a0) < 1, a0 != 1 && a0 != -1), "invalid domain atanh("FMT")", VAL(a0));
  NUM f0 = atanh(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, q = (1-a0)*(1+a0), // no cancellation near +-1
      f1 = 1/q, f2 = f1*f1, f4 = f2*f2;
  // fill orders <= MANUAL_EXPANSION_ORD
  switch(MIN(to, MANUAL_EXPANSION_ORD)) {
  case 6: ord_coef[6] = a0*(1 + a2*(10./3 + a2)) *f4*f2; /* FALLTHRU */
  case 5: ord_coef[5] = (1./5 + a2*(2 + a2)) *f4*f1;     /* FALLTHRU */
  case 4: ord_coef[4] = a0*(1 + a2) *f4;                 /* FALLTHRU */
  case 3: ord_coef[3] = (1./3 + a2) *f2*f1;              /* FALLTHRU */
  case 2: ord_coef[2] = a0 *f2;                          /* FALLTHRU */
  case 1: ord_coef[1] = f1;                              /* FALLTHRU */
  case 0: ord_coef[0] = f0;                              break;
  assert(!"unexpected missing coefficients");
  }
  // (1-x*x) f' = 1, using normalized Taylor coefficients
  for (ord_t o = 1+MANUAL_EXPANSION_ORD; o <= to; ++o)
    ord_coef[o] = (2*(o-1.)*a0*ord_coef[o-1] + (o-2.)*ord_coef[o-2]) / (o*q);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(acoth) (const T *a, T *c)                    // checked for real and complex
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ensure(SELECT(fabs(a0) > 1, a0 != 1 && a0 != -1 && a0 != 0), "invalid domain acoth("FMT")", VAL(a0));

  NUM f0 = atanh(NUMF(inv)(a0));
  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, q = (1-a0)*(1+a0), // no cancellation near +-1
      f1 = 1/q, f2 = f1*f1, f4 = f2*f2;
  // fill orders <= MANUAL_EXPANSION_ORD
  switch(MIN(to, MANUAL_EXPANSION_ORD)) {
  case 6: ord_coef[6] = a0*(1 + a2*(10./3 + a2)) *f4*f2; /* FALLTHRU */
  case 5: ord_coef[5] = (1./5 + a2*(2 + a2)) *f4*f1;     /* FALLTHRU */
  case 4: ord_coef[4] = a0*(1 + a2) *f4;                 /* FALLTHRU */
  case 3: ord_coef[3] = (1./3 + a2) *f2*f1;              /* FALLTHRU */
  case 2: ord_coef[2] = a0 *f2;                          /* FALLTHRU */
  case 1: ord_coef[1] = f1;                              /* FALLTHRU */
  case 0: ord_coef[0] = f0;                              break;
  assert(!"unexpected missing coefficients");
  }
  // (1-x*x) f' = 1, using normalized Taylor coefficients
  for (ord_t o = 1+MANUAL_EXPANSION_ORD; o <= to; ++o)
    ord_coef[o] = (2*(o-1.)*a0*ord_coef[o-1] + (o-2.)*ord_coef[o-2]) / (o*q);

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(asinhc) (const T *a, T *c)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");

  NUM a0 = a->coef[0];
  NUM f0 = NUMF(asinhc)(a0);
  ord_t to = c->mo;

  if (!to || FUN(isval)(a)) {
    FUN(setval)(c,f0); DBGFUN(<-); return;
  }

  if (fabs(a0) > 0.62) { // asinhc(x), |x| > 0.62
    T *t = GET_TMPX(c);
    FUN(asinh)(a,t);
    FUN(div)(t,a,c);
    FUN(seti)(c,0,0,f0); // scalar part not very accurate
    REL_TMPX(t); DBGFUN(<-); return;
  }

  NUM ord_coef[to+1];

  if (fabs(a0) > 1e-12 && asinc_coef(a0,1,to,ord_coef)) {
    ord_coef[0] = f0;
  } else if (fabs(a0) > 1e-12) { // asinhc(x), 1e-12 < |x| <= 0.62
    FOR(i,to+1) ord_coef[i] = 0;

    enum { ord = DESC_MAX_ORD+1 };
    num_t tmp_coef[ord+1];
    tmp_coef[0] = -1./6;
    FOR(i,1,ord+1) tmp_coef[i] = -tmp_coef[i-1] * SQR(2*i+1.)/(i*(4*i+6.));

    for (ord_t o = 1; o <= to; o += 2) {
      NUM a0pi = 1, dc1, dc2;
      // Normalize before summation to avoid growing factorial intermediates.
      if (o > 1) FOR(i,ord+1)
        tmp_coef[i] *= -CUB(2.*i+o) / ((2*i+o+2)*o*(o+1.));
      FOR(i,ord+1) {
        ord_coef [ o          ] += (dc1=a0*SQR(a0pi)*tmp_coef[i]*(  o+1));
        ord_coef [(o+1)%(to+1)] += (dc2=   SQR(a0pi)*tmp_coef[i]*(2*i+1));
        if (fabs(dc1)/fabs(ord_coef[o])            < SQR(DBL_EPSILON) &&
            fabs(dc2)/fabs(ord_coef[(o+1)%(to+1)]) < SQR(DBL_EPSILON)) {
          if (DBG_SERIES)
            printf("asinhc: i=%d, o=%d, to=%d, |a0|=%.16e, |dc|=%.16e\n",
                            i, o, to, fabs(a0), MAX(fabs(dc1),fabs(dc2)));
          break;
        } else if (i == ord) {
          if (DBG_SERIES)
            printf("asinhc: i=%d, o=%d, to=%d, |a0|=%.16e, |dc|=%.16e\n",
                            i, o, to, fabs(a0), MAX(fabs(dc1),fabs(dc2)));
          trace(1, "asinhc did not converged after %d iterations", i);
        }
        a0pi *= a0;
      }
    }
    ord_coef[0] = f0;
  } else { // asinhc(x), |x| <= 1e-12
    cardinal_coef(a0,-1,TRUE,to,ord_coef);
    ord_coef[0] = f0;
  }

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(erf) (const T *a, T *c)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");

  // erf(z) = 2/sqrt(pi) \int_0^z exp(-t^2) dt
  NUM a0 = a->coef[0];
  NUM f0 = NUMF(erf)(a0);

  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,f0); DBGFUN(<-); return; }

  NUM ord_coef[to+1], a2 = a0*a0, f1 = M_2_SQRTPI*exp(-a2);
  ord_coef[0] = f0;
  ord_coef[1] = f1;
  for (ord_t o = 2; o <= to; ++o)
    ord_coef[o] = -2*((o-2)*ord_coef[o-2]/(o-1.) + ord_coef[o-1]*a0) / o;

  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

void
FUN(erfc) (const T *a, T *c)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM f0 = NUMF(erfc)(a->coef[0]);
  FUN(erf)(a,c);
  FUN(scl)(c,-1,c);
  FUN(seti)(c,0,0,f0);
  DBGFUN(<-);
}

void
FUN(erfi) (const T *a, T *c) // erfi(z) = -i erf(iz)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
#ifdef MAD_CTPSA_IMPL
  mad_ctpsa_scl(a, I, c);
  mad_ctpsa_erf(c, c);
  mad_ctpsa_scl(c,-I, c);
#else
  ctpsa_t *t = GET_TMPC(c);
  mad_ctpsa_cplx(a , NULL, t);
  mad_ctpsa_scl (t, I, t);
  mad_ctpsa_erf (t, t);
  mad_ctpsa_scl (t,-I, t);
  mad_ctpsa_real(t, c);
  REL_TMPC(t);
#endif
  DBGFUN(<-);
}

void
FUN(erfcx) (const T *a, T *c) // normalized erfc, erfcx(z) = wf(iz)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
#ifdef MAD_CTPSA_IMPL
  mad_ctpsa_scl(a, I, c);
  mad_ctpsa_wf (c, c);
#else
  ctpsa_t *t = GET_TMPC(c);
  mad_ctpsa_cplx(a , NULL, t);
  mad_ctpsa_scl (t, I, t);
  mad_ctpsa_wf  (t, t);
  mad_ctpsa_real(t, c);
  REL_TMPC(t);
#endif
  DBGFUN(<-);
}

// Normalized Gaussian coefficients. Scaling preserves subnormal coefficients
// even when exp(-x*x) itself rounds to zero.
static void
wf_real_coefs (num_t x, ord_t n, num_t cw[])
{
  if (fabs(x) > 32) { FOR(k,n+1) cw[k] = 0; return; }
  num_t x2 = x*x, shift = x2 > 512 ? 512 : 0;
  cw[0] = exp(-x2+shift);
  if (n) cw[1] = -2*x*cw[0];
  for (ord_t k = 2; k <= n; ++k) cw[k] = -2*(x*cw[k-1]+cw[k-2])/k;
  if (shift) { num_t s = exp(-shift); FOR(k,n+1) cw[k] *= s; }
}

#ifdef MAD_CTPSA_IMPL

// --- double-double arithmetic (hi+lo, ~106 bits) ---------------------------------------------o
// Used for the Taylor coefficients of wf near the origin and near the real axis, where they are
// obtained from a Maclaurin series which loses exp(|a0|^2) and a recurrence which loses
// (2|a0|^2)^k/k! relative accuracy: both exceed the double precision but not the double-double one.

typedef struct { double hi, lo; } dd_t;
typedef struct { dd_t re, im; } ddc_t;

static inline dd_t
dd_quick (double a, double b) // |a| >= |b|
{ double s = a+b; return (dd_t){ s, b-(s-a) }; }

static inline dd_t
dd_two_sum (double a, double b)
{ double s = a+b, bb = s-a; return (dd_t){ s, (a-(s-bb))+(b-bb) }; }

static inline dd_t
dd_add (dd_t x, dd_t y)
{
  dd_t s = dd_two_sum(x.hi, y.hi), t = dd_two_sum(x.lo, y.lo);
  s = dd_quick(s.hi, s.lo+t.hi);
  return dd_quick(s.hi, s.lo+t.lo);
}

static inline dd_t
dd_neg (dd_t x) { return (dd_t){ -x.hi, -x.lo }; }

static inline dd_t
dd_mul (dd_t x, dd_t y)
{
  double p = x.hi*y.hi;
  double e = fma(x.hi, y.hi, -p) + (x.hi*y.lo + x.lo*y.hi);
  return dd_quick(p, e);
}

static inline dd_t
dd_div_d (dd_t x, double n) // x / n, n exactly representable
{
  double q1 = x.hi/n, p = q1*n, e = fma(q1, n, -p);
  double r = ((x.hi-p)-e)+x.lo, q2 = r/n;
  return dd_quick(q1, q2);
}

static inline ddc_t
ddc_add (ddc_t x, ddc_t y) { return (ddc_t){ dd_add(x.re,y.re), dd_add(x.im,y.im) }; }

static inline ddc_t
ddc_mul (ddc_t x, ddc_t y)
{
  return (ddc_t){ dd_add(dd_mul(x.re,y.re), dd_neg(dd_mul(x.im,y.im))),
                  dd_add(dd_mul(x.re,y.im), dd_mul(x.im,y.re)) };
}

static inline ddc_t
ddc_mul_d (ddc_t x, double d) // exact for d = +-2
{ return (ddc_t){ { x.re.hi*d, x.re.lo*d }, { x.im.hi*d, x.im.lo*d } }; }

static inline dd_t
dd_exp (dd_t a) // |a| < 700: a = k ln2 + r, exp(a) = 2^k exp(r), |r| <= ln2/2
{
  const dd_t ln2 = { 0.6931471805599453, 2.3190468138462996e-17 };
  double kd = floor(a.hi/ln2.hi + 0.5);
  int k = kd;
  dd_t r = dd_add(a, dd_neg(dd_mul(ln2, (dd_t){ k, 0 }))), s = { 1, 0 }, t = { 1, 0 };
  for (int n = 1; n <= 24; ++n) { t = dd_div_d(dd_mul(t, r), n); s = dd_add(s, t); }
  return (dd_t){ ldexp(s.hi, k), ldexp(s.lo, k) };
}

static inline void
dd_sincos (dd_t b, dd_t *sn, dd_t *cs) // |b| < 1e3: b = n pi/2 + r, |r| <= pi/4
{
  const dd_t hpi = { 1.5707963267948966, 6.123233995736766e-17 };
  double nd = floor(b.hi/hpi.hi + 0.5);
  int n = nd;
  dd_t r = dd_add(b, dd_neg(dd_mul(hpi, (dd_t){ n, 0 }))), r2 = dd_mul(r, r);
  dd_t s = r, c = { 1, 0 }, ts = r, tc = { 1, 0 };
  for (int m = 1; m <= 14; ++m) {
    tc = dd_neg(dd_div_d(dd_mul(tc, r2), (2*m-1)*(2*m))); c = dd_add(c, tc);
    ts = dd_neg(dd_div_d(dd_mul(ts, r2), (2*m)*(2*m+1))); s = dd_add(s, ts);
  }
  switch (n & 3) {
    case 0: *sn = s;         *cs = c;         break;
    case 1: *sn = c;         *cs = dd_neg(s); break;
    case 2: *sn = dd_neg(s); *cs = dd_neg(c); break;
    default:*sn = dd_neg(c); *cs = s;         break;
  }
}

// Taylor coefficients of w(a0+x), w(z) = exp(-z^2) erfc(-iz): the value from a Maclaurin series,
// then w' = -2 z w + 2i/sqrt(pi) gives (k+1) c_(k+1) = -2 (a0 c_k + c_(k-1)). Any a0, but only
// accurate where the double-double precision absorbs the losses (see wf_coefs). The series is
//   |Im a0| <= |Re a0| : w = exp(-z^2) (1 + i 2/sqrt(pi) F), F = sum_n z^(2n+1)/(n! (2n+1)),
//                        no cancellation on the real axis, loses exp(2 Im(a0)^2);
//   |Im a0| >  |Re a0| : w = sum_m (-1)^m z^2m/m! + i 2/sqrt(pi) sum_m (-2)^m z^(2m+1)/(2m+1)!!,
//                        no cancellation on the imaginary axis, loses exp(2 Re(a0)^2).
static void
wf_dd (NUM a0, ord_t to, NUM cw[])
{
  const dd_t kappa = { 1.1283791670955126, 1.533545961316588e-17 }; // 2/sqrt(pi)
  double x = creal(a0), y = cimag(a0);
  ddc_t z = { { x, 0 }, { y, 0 } }, z2 = ddc_mul(z,z), c0;
  int M = (int)(2.5*(x*x+y*y)) + 40;                               // terms z^2M/M! < 1e-34
  dd_t one = { 1, 0 };

  if (fabs(y) <= fabs(x)) {
    ddc_t t = { one, { 0, 0 } }, F = t;                            // F/z = sum_m t_m/(2m+1), t_m = z2^m/m!
    for (int m = 1; m <= M; ++m) {
      t = ddc_mul(t, z2);
      t.re = dd_div_d(t.re, m); t.im = dd_div_d(t.im, m);
      F.re = dd_add(F.re, dd_div_d(t.re, 2*m+1)); F.im = dd_add(F.im, dd_div_d(t.im, 2*m+1));
    }
    F = ddc_mul(z, F);
    // exp(-z^2) = exp(y^2-x^2) (cos(2xy) - i sin(2xy)), exponents exact before the rounding
    double p1 = y*y, e1 = fma(y, y, -p1), p2 = x*x, e2 = fma(x, x, -p2), q = x*y, eq = fma(x, y, -q);
    dd_t ea = dd_exp(dd_add((dd_t){ p1, e1 }, (dd_t){ -p2, -e2 })), sn, cs;
    dd_sincos((dd_t){ 2*q, 2*eq }, &sn, &cs);
    ddc_t G = { dd_mul(ea, cs), dd_neg(dd_mul(ea, sn)) };
    ddc_t ikF = { dd_neg(dd_mul(F.im, kappa)), dd_mul(F.re, kappa) };
    ikF.re = dd_add(ikF.re, one);                                  // 1 + i kappa F
    c0 = ddc_mul(G, ikF);
  } else {
    ddc_t tE = { one, { 0, 0 } }, tO = tE, E = tE, O = tE;         // t_m = (-z2)^m/m!, (-2 z2)^m/(2m+1)!!
    for (int m = 1; m <= M; ++m) {
      tE = ddc_mul(tE, z2);
      tE.re = dd_neg(dd_div_d(tE.re, m)); tE.im = dd_neg(dd_div_d(tE.im, m));
      tO = ddc_mul_d(ddc_mul(tO, z2), -2);
      tO.re = dd_div_d(tO.re, 2*m+1); tO.im = dd_div_d(tO.im, 2*m+1);
      E = ddc_add(E, tE); O = ddc_add(O, tO);
    }
    ddc_t zO = ddc_mul(z, O);                                      // w = E + i kappa z O
    ddc_t ikzO = { dd_neg(dd_mul(zO.im, kappa)), dd_mul(zO.re, kappa) };
    c0 = ddc_add(E, ikzO);
  }

  ddc_t cm = c0, c1 = ddc_mul_d(ddc_mul(z, c0), -2);                // c_1 = -2 a0 c_0 + i kappa
  c1.im = dd_add(c1.im, kappa);
  cw[0] = c0.re.hi + I*c0.im.hi;
  if (to >= 1) cw[1] = c1.re.hi + I*c1.im.hi;
  ddc_t ck = c1;
  for (ord_t k = 1; k < to; ++k) {                                 // (k+1) c_(k+1) = -2 (a0 c_k + c_(k-1))
    ddc_t n = ddc_mul_d(ddc_add(ddc_mul(z, ck), cm), -2);
    n.re = dd_div_d(n.re, k+1); n.im = dd_div_d(n.im, k+1);
    cw[k+1] = n.re.hi + I*n.im.hi;
    cm = ck; ck = n;
  }
}

// log(1+v)-v without cancellation near zero.
static NUM
wf_log1pm (NUM v)
{
  if (fabs(v) > 0.25) return log(1+v)-v;
  NUM t = -v*v/2, s = t;
  for (int j = 3; j <= 28; ++j) { t *= -v*(j-1)/j; s += t; }
  return s;
}

// c_(K+1)/c_K from the integral of t^K exp(-t^2+2ibt), on a horizontal
// contour through its saddle. K >= 2|b|^2+60 makes the vertical end negligible.
// Scaling at the saddle avoids both overflow and oscillatory cancellation.
static NUM
wf_seed (NUM b, int K)
{
  NUM t = (I*b+sqrt(2.*K-b*b))/2, s0 = 0, s1 = 0;
  for (int j = -80; j <= 80; ++j) {
    num_t u = j*0.125;
    if (u <= -creal(t)) continue;
    NUM e = exp(K*wf_log1pm(u/t)-u*u);
    s0 += e; s1 += (t+u)*e;
  }
  return 2.*I/(K+1)*(s1/s0);
}

// Backward recurrence, storing only the orders requested by the caller.
// At high orders the saddle seed retains the Gaussian solution near the real
// axis, where a zero Miller seed selects the wrong linear combination.
static void
wf_miller (NUM b, ord_t to, NUM cw[])
{
  int K = (int)(2*(creal(b)*creal(b)+cimag(b)*cimag(b))) + 60 + to;
  // Omit the saddle seed only at low orders or after exp(-40) damping.
  log_t seed = to > 14 && 2*cimag(b)*(sqrt(2.*K)-sqrt(2.*to)) < 40;
  NUM cp = seed ? wf_seed(b,K) : 0, ck = 1;
  for (int k = K; k > 0; --k) {
    NUM cm = -0.5*(k+1)*cp - b*ck;
    if (fabs(cm) > 1e150) {
      cm *= 1e-150; ck *= 1e-150;
      FOR(j,k,to+1) cw[j] *= 1e-150;
    }
    cp = ck; ck = cm;
    if (k-1 <= to) cw[k-1] = cm;
  }
  NUM s = 2*I/M_SQRTPI/(cw[1] + 2*b*cw[0]);
  FOR(k,to+1) cw[k] *= s;
}

// Taylor coefficients of w about b, Im(b) >= 0, from the asymptotic expansion
//   c_k = i/sqrt(pi) (-1)^k sum_m (2m-1)!!/2^m binom(2m+k,k) b^-(2m+1+k)
// summed up to its smallest term (relative accuracy ~ exp(-|b|^2)), valid for k << |b|^2/2.
static void
wf_asym (NUM b, ord_t to, NUM cw[])
{
  NUM ib = 1/b, ib2 = ib*ib;

  for (ord_t k = 0; k <= to; ++k) {
    NUM t = ib, sum = 0;
    for (ord_t j = 0; j < k; ++j) t *= ib;                 // b^-(k+1)
    // the terms may first grow (large k), then decrease down to a minimum, then diverge
    for (int m = 0, dec = 0; m < 400; ++m) {
      sum += t;
      NUM tn = t*ib2*((2.*m+k+1)*(2.*m+k+2)/(4.*(m+1)));
      if (fabs(tn) < fabs(t)) dec = 1; else if (dec) break;
      if (dec && fabs(tn) <= 1e-18*fabs(sum)) { sum += tn; break; }
      t = tn;
    }
    cw[k] = I/M_SQRTPI*(k & 1 ? -sum : sum);
  }
}

// exp(-z^2) with the exponent -z^2 = (y^2-x^2) - 2ixy evaluated exactly (hi+lo), otherwise its
// rounding error (|z|^2 eps) would spread over the result.
static NUM
wf_gauss (NUM z)
{
  double x = creal(z), y = cimag(z);
  double p1 = y*y, e1 = fma(y, y, -p1), p2 = x*x, e2 = fma(x, x, -p2);
  dd_t A = dd_add((dd_t){ p1, e1 }, (dd_t){ -p2, -e2 });           // y^2 - x^2
  double q = x*y, eq = fma(x, y, -q);
  dd_t B = { -2*q, -2*eq };                                         // -2xy
  double ea = exp(A.hi)*(1 + A.lo), s = sin(B.hi), c = cos(B.hi);
  return ea*((c - B.lo*s) + I*(s + B.lo*c));
}

// Taylor coefficients 0..n of w about a0 (see the independent Decimal reference
// in tests/utests/data/wf_reference.py). Double-double Maclaurin summation is
// used in the low-order strip and near the origin while recurrence error stays
// bounded. Otherwise use backward recurrence, or the cheaper asymptotic series
// when |a0| >= max(10,2n). In the lower half plane use
// w(z) = 2 exp(-z^2) - w(-z).
static void
wf_coefs (NUM a0, ord_t n, NUM cw[])
{
  // yc at |a0| = 3, 3.5, ..., 9: the DD series is better below, the Miller recurrence above
  static const double yc[] = { 99, 2.6, 2.4, 2.25, 2.0, 2.0, 1.8, 1.3, 0.9, 0.55, 0.3, 0.12, 0 };
  double r = fabs(a0), y = fabs(cimag(a0)), h = 0;

  if (r < 9) {
    if (r < 3) h = 99;
    else { int i = (int)(2*(r-3)); h = yc[i] + (yc[i+1]-yc[i])*(2*(r-3)-i); }
  }
  // Bound high-order amplification to retain double precision from 32 digits.
  if ((n <= 14 && y < h) || (r < 3 && 2*y*sqrt(2.*n)+r*r < 30)) {
    wf_dd(a0, n, cw); return;
  }

  NUM b = cimag(a0) >= 0 ? a0 : -a0;
  if (r >= 10 && r >= 2*n) wf_asym(b, n, cw); else wf_miller(b, n, cw);

  if (cimag(a0) < 0) {                                              // reflection
    NUM e[n+1];
    e[0] = wf_gauss(a0);
    if (n >= 1) e[1] = -2*a0*e[0];
    for (ord_t o = 2; o <= n; ++o) e[o] = -2*(a0*e[o-1] + e[o-2])/o;
    for (ord_t o = 0; o <= n; ++o) cw[o] = 2*e[o] - (o & 1 ? -cw[o] : cw[o]);
  }
}

#endif

void
FUN(wf) (const T *a, T *c)
{
  assert(a && c); DBGFUN(->);
  ensure(IS_COMPAT(a,c), "incompatibles GTPSA (descriptors differ)");
  NUM a0 = a->coef[0];
  ord_t to = c->mo;
  if (!to || FUN(isval)(a)) { FUN(setval)(c,NUMF(wf)(a0)); DBGFUN(<-); return; }

  NUM ord_coef[to+1];
#ifdef MAD_CTPSA_IMPL
  wf_coefs(a0, to, ord_coef);
  if (!cimag(a0)) { // keep the small real Gaussian part on the real axis
    num_t g[to+1];
    wf_real_coefs(creal(a0),to,g);
    FOR(k,to+1) ord_coef[k] = g[k]+I*cimag(ord_coef[k]);
  }
#else
  wf_real_coefs(a0,to,ord_coef);
#endif
  fun_taylor(a,c,to,ord_coef);
  DBGFUN(<-);
}

// --- without complex-by-value version ---------------------------------------o

#ifdef MAD_CTPSA_IMPL

void FUN(inv_r) (const T *a, num_t v_re, num_t v_im, T *c)
{ FUN(inv)(a, CPX(v), c); }

void FUN(invsqrt_r) (const T *a, num_t v_re, num_t v_im, T *c)
{ FUN(invsqrt)(a, CPX(v), c); }

void FUN(pown_r) (const T *a, num_t v_re, num_t v_im, T *c)
{ FUN(pown)(a, CPX(v), c); }

#endif

// --- end --------------------------------------------------------------------o

/*
Recurrence of Taylor coefficients:
----------------------------------
(f(g(x)))'   = f'(g(x)).g'(x)
(f(x).g(x))' = f'(x)g(x) + f(x)g'(x)

-- sinc(z) -----
[0] sinc(z)     =   sin(z)/z ; cos(z)/z = [c] ; sin(z) = sz ; cos(z) = cz
[1] sinc(z)'    =  cz/z -1sz/z^2                                                     =  [c]-1*[0]/z
[2] sinc(z)''   = -sz/z -2cz/z^2 +2!sz/z^3                                           = -[0]-2*[1]/z
[3] sinc(z)'''  = -cz/z +3sz/z^2 +3!cz/z^3 - 3!sz/z^4                                = -[c]-3*[2]/z
[4] sinc(z)^(4) =  sz/z +4cz/z^2 -12sz/z^3 - 4!cz/z^4 + 4!sz/z^5                     =  [0]-4*[3]/z
[5] sinc(z)^(5) =  cz/z -5sz/z^2 -20cz/z^3 + 60sz/z^4 + 5!cz/z^5 -5!sz/z^6           =  [c]-5*[4]/z
[6] sinc(z)^(6) = -sz/z -6cz/z^2 +30sz/z^3 +120cz/z^4 -360sz/z^5 -6!cz/z^6 +6!sz/z^7 = -[0]-6*[5]/z

-- erf(z) -----
[0] erf(z)
[1] erf(z)'    =     1
[2] erf(z)''   = -2*      z                                   = -2*(0*[0]+[1]*z)
[3] erf(z)'''  = -2*(1 -2*z^2)                                = -2*(1*[1]+[2]*z)
[4] erf(z)^(4) = -2*(-4*z -2*(1-2*z^2)*z)                     = -2*(2*[2]+[3]*z)
[5] erf(z)^(5) = -2*(-6*(1-2*z^2) +4*(3*z-2*z^3)*z)           = -2*(3*[3]+[4]*z)
[6] erf(z)^(6) = -2*(16*(3*z-2*z^3) +4*(3-12*z^2+4*z^4)*z)    = -2*(4*[4]+[5]*z)
                   % *exp(-z^2) *2/sqrt(pi)

demonstration
{0} = 0
{1} = 1 *exp(-z^2)
(exp(-z^2))'
    = exp'(-z^2).(-z^2)'
{2} = -2*z *exp(-z^2)                                         = -2*(0*{0}+{1}*z)
-2*(z*exp(-z^2))'
    = -2*(z'*exp(-z^2) + z*(exp(-z^2))')
    = -2*(exp(-z^2) + z*(-2*z*exp(-z^2)))
{3} = -2* (1 -2*z^2) *exp(-z^2)                               = -2*(1*{1}+{2}*z)
-2*((1-2*z^2)*exp(-z^2))' =
    = -2*((1-2*z^2)'*exp(-z^2) + (1-2*z^2)*(exp(-z^2))')
    = -2*(-4*z*exp(-z^2) + (1-2*z^2)*(-2*z*exp(-z^2)))
{4} = -2*(-4*z -2*(1-2*z^2)*z) *exp(-z^2)                     = -2*(2*{2}+{3}*z)
    =  4*(3*z-2*z^3) *exp(-z^2)
4*((3*z-2*z^3)*exp(-z^2))' =
    = 4*((3*z-2*z^3)'*exp(-z^2) + (3*z-2*z^3)*(exp(-z^2))')
    = 4*(3*(1-2*z^2)*exp(-z^2) + (3*z-2*z^3)*(-2*z*exp(-z^2)))
{5} = -2*(3*-2*(1-2*z^2) + 4*(3*z-2*z^3)*z) *exp(-z^2)        = -2*(3*{3}+{4}*z)
    = 4*(3-12*z^2+4*z^4) *exp(-z^2)
4*((3-12*z^2+4*z^4)*exp(-z^2))' =
    = 4*((3-12*z^2+4*z^4)'*exp(-z^2) + (3-12*z^2+4*z^4)*(exp(-z^2))')
    = 4*((-24*z+16*z^3)*exp(-z^2) + (3-12*z^2+4*z^4)*(-2*z*exp(-z^2)))
    = 4*(-2*(12*z-8*z^3) -2*(3-12*z^2+4*z^4)*z) *exp(-z^2)
{6} = -2*(16*(3*z-2*z^3) +4*(3-12*z^2+4*z^4)*z) *exp(-z^2)    = -2*(4*{4}+{5}*z)
    = 4*(-30*z+40*z^3-8*z^5) *exp(-z^2)
...

-- erfcx(z) -----
erfcx(z)     = exp(z^2) erfc(z)        =              H_{-1}(z) * 2/sqrt(pi)
erfcx(z)'    = H_{-1}(z)' * 2/sqrt(pi) = -       2    H_{-2}(z) * 2/sqrt(pi)
erfcx(z)''   = H_{-2}(z)' * 2/sqrt(pi) = -     2*4    H_{-3}(z) * 2/sqrt(pi)
erfcx(z)'''  = H_{-3}(z)' * 2/sqrt(pi) = -   2*4*6    H_{-4}(z) * 2/sqrt(pi)
erfcx(z)^(4) = H_{-4}(z)' * 2/sqrt(pi) = - 2*4*6*8    H_{-5}(z) * 2/sqrt(pi)
erfcx(z)^(5) = H_{-5}(z)' * 2/sqrt(pi) = - 2*4*6*8*10 H_{-6}(z) * 2/sqrt(pi)

demonstration
H_n(z)' = 2n H_{n-1}(z)
H_n(z)  = 2z H_{n-1}(z) - 2n H_{n-2}(z)        , n >  0
H_n(z)  = 1/(2n+2) [2z H_{n+1}(z) - H_{n+2}(z)], n < -1

H_n(z)  = 1/(2n+2) [2z H_{n+1}(z) - H_{n+2}(z)], n < -1

H_{ 0}(z) = 1
H_{-1}(z) = erfcx(z) / (2/sqrt(pi))
H_{-2}(z) = -1/2 [2z H_{-1}(z) - H_{ 0}(z)]
H_{-3}(z) = -1/4 [2z H_{-2}(z) - H_{-1}(z)]
H_{-4}(z) = -1/6 [2z H_{-3}(z) - H_{-2}(z)]
H_{-5}(z) = -1/8 [2z H_{-4}(z) - H_{-3}(z)]

n=-(o+1)
H_{n}(z) = H[o+1] = 1/(-2*o) [2z H[o] - H[o-1]] = [0.5*H[o-1] - z H[o]] / o

Plot[HermiteH(-4, z) - (-1/6 (2z HermiteH(-3,z) - HermiteH(-2,z))), {z,-10,10}]

-- Wf(z) -----
Wf(z)     = exp(-z^2) erfc(-iz)
Wf(z)'    =  -2    z^1                       Wf(z) +                     2i/sqrt(pi)
Wf(z)''   =   2  (2z^2 - 1)                  Wf(z) - 2    z^1            2i/sqrt(pi)
Wf(z)'''  =  -4  (2z^3 - 3z)                 Wf(z) + 4  ( z^2- 1)        2i/sqrt(pi)
Wf(z)^(4) =   4  (4z^4 - 12z^2 +  3)         Wf(z) - 4  (2z^3- 5z)       2i/sqrt(pi)
Wf(z)^(5) =  -8  (4z^5 - 20z^3 + 15z)        Wf(z) + 8  (2z^4- 9z^2+ 4)  2i/sqrt(pi)
Wf(z)^(6) =   8  (8z^6 - 60z^4 + 90z^2 - 15) Wf(z) - 8  (4z^5-28z^3+33z) 2i/sqrt(pi)
*/
