/*
 o-----------------------------------------------------------------------------o
 |
 | TPSA map operation module implementation
 |
 | Methodical Accelerator Design - Copyright (c) 2016+
 | Support: http://cern.ch/mad  - mad at cern.ch
 | Authors: L. Deniau, laurent.deniau at cern.ch
 | Contrib: -
 |
 o-----------------------------------------------------------------------------o
 | You can redistribute this file and/or modify it under the terms of the GNU
 | General Public License GPLv3 (or later), as published by the Free Software
 | Foundation. This file is distributed in the hope that it will be useful, but
 | WITHOUT ANY WARRANTY OF ANY KIND. See http://gnu.org/licenses for details.
 o-----------------------------------------------------------------------------o
*/

#include <float.h>
#include <string.h>

#include "mad_mem.h"
#ifdef    MAD_CTPSA_IMPL
#include "mad_ctpsa_impl.h"
#else
#include "mad_tpsa_impl.h"
#endif

#define DEBUG_CONVERT 0
#define TC (const T**)

// --- local ------------------------------------------------------------------o

static inline void
check_same_desc (ssz_t na, const T *ma[])
{
  assert(ma);
  FOR(i,1,na)
    ensure(ma[i]->d == ma[i-1]->d, "incompatibles GTPSA (descriptors differ)");
}

static inline void
check_compat (ssz_t na, const T *ma[], const T *mb[], T *mc[])
{
  assert(ma && mc);
  ensure(na>0, "invalid map sizes (zero or negative sizes)");
  check_same_desc(na,ma);
  check_same_desc(na, TC mc);
  ensure(IS_COMPAT(*ma,*mc), "incompatibles GTPSA (descriptors differ)");

  if (mb) {
    check_same_desc(na,mb);
    ensure(IS_COMPAT(*ma,*mb), "incompatibles GTPSA (descriptors differ)");
  }
}

static inline log_t
is_aliased (const T *a, ssz_t n, const T *ma[])
{
  FOR(i,n) if (a == ma[i]) return TRUE;
  return FALSE;
}

static inline void
print_damap (ssz_t na, const T *ma[], FILE *fp_)
{
  char nam[NAMSZ];

  if (!fp_) fp_ = stdout;

  FOR(i,na) {
    strcpy(nam, ma[i]->nam);
    if (!nam[0]) snprintf(nam, sizeof(nam), "#%d", i+1);
    FUN(print)(ma[i], nam, 1e-15, 0, fp_);
  }

  (void)print_damap;
}

static inline void
fgrad (ssz_t na, const T *ma[], const T *b, T *c, T *t[])
{
  FUN(clear)(c);
  FOR(i,na) {
    FUN(deriv)(b    , t[0], i+1 );
    FUN(mul)  (ma[i], t[0], t[1]);
    FUN(add)  (c    , t[1], c   );
  }
}

static inline void
liebra (ssz_t na, const T *ma[], const T *mb[], T *mc[], T *t[])
{
  FOR(i,na) {
    fgrad(na, mb, ma[i], mc[i], t);
    fgrad(na, ma, mb[i], t[2] , t);
    FUN(sub)(t[2], mc[i], mc[i]);
  }
}

static inline num_t
mnrm (ssz_t na, const T *ma[])
{
  num_t nrm = 0;
  FOR(i,na) nrm += FUN(nrm)(ma[i]);
  return nrm;
}

static inline void
exppb (ssz_t na, const T *ma[], ssz_t nb, const T *mb[], T *mc[], T *t[])
{
  const int nmax = 100;
  const num_t nrm_min1 = 1e-9 , nrm_min2 = 100*DBL_EPSILON*na;
//const num_t nrm_min1 = 1e-10, nrm_min2 =   4*DBL_EPSILON*na;

  FOR(i,nb) {
    num_t nrm_ = INFINITY;
    log_t conv = FALSE;

    FUN(copy)(mb[i], t[0]);
    FUN(copy)(mb[i], mc[i]);

    idx_t n;
    for (n=1; n <= nmax; ++n) {
      if (n==nmax/4) trace(2, "exppb: n=%d (slow convergence)", n);
      FUN(scl)(t[0], 1.0/n, t[1]);
      fgrad(na, ma, t[1], t[0], &t[2]);
      FUN(add)(mc[i], t[0], mc[i]);

      // check for convergence (avoid oscillations around very small values)
      const num_t nrm = FUN(nrm)(t[0]);
      if (nrm <= nrm_min2 || (conv && nrm >= nrm_))
        break;

      // convergence looks ok, just refine
      if (nrm <= nrm_min1) conv = TRUE;

      nrm_ = nrm;
    }

    if (n > nmax)
      warn("exppb did not converged after %d iterations for variable %d",nmax,i);
  }
}

static inline void // see E. Forest's 2nd book, ch11
logpb (ssz_t na, const T *ma[], T *mc[], T *t[], num_t eps)
{
  const int nmax = 100;
  const num_t nrm_min1 = 1e-9 , nrm_min2 = 100*DBL_EPSILON*na;
//const num_t nrm_min1 = 1e-10, nrm_min2 =   4*DBL_EPSILON*na;
  num_t nrm = 1e4, nrm_ = INFINITY, nrm0 = mnrm(na, ma);
  num_t epsone = eps ? eps : nrm0/1000;
  log_t conv = FALSE;

  // temporary damaps
  T **t0 = &t[4+0*na];
  T **t1 = &t[4+1*na];
  T **t2 = &t[4+2*na];
  T **t3 = &t[4+3*na];
  T **t4 = &t[4+4*na];

  idx_t n;
  for (n=1; n <= nmax; ++n) {
    if (n==nmax/4) trace(2, "logpb: n=%d (slow convergence)", n);

    FOR(i,na) FUN(scl) (mc[i], -1, t1[i]);     // t1 = -mc
    exppb(na, TC t1, na, ma, t0, t);           // t0 = exp(:-mc:) ma
    FOR(i,na) FUN(seti)(t0[i], i+1, 1, -1);    // t0 = t0-Id

    if (nrm < epsone) {
      FOR(i,na) {  // t2 = -0.5*fgrad(t0, t0_i)
        fgrad(na, TC t0, t0[i], t2[i], &t[2]);
        FUN(scl)(t2[i], -0.5, t2[i]);
      }
      FOR(i,na) {  // t3 = -0.5*fgrad(t2, t0_i) - 1/6*fgrad(t0, t2_i)
        fgrad(na, TC t2, t0[i], t3[i], &t[2]);
        fgrad(na, TC t0, t2[i], t4[i], &t[2]);
        FUN(axpbypc)(-0.5, t3[i], -1.0/6, t4[i], 0, t3[i]);
      }
      FOR(i,na) {  // t0 = t0+t2+t3
        FUN(add)(t0[i], t2[i], t0[i]);
        FUN(add)(t0[i], t3[i], t0[i]);
      }

      liebra(na, TC mc, TC t0, t1, t); // t1 = <mc, t0>
      liebra(na, TC mc, TC t1, t2, t); // t2 = <mc, <mc, t0>>
      liebra(na, TC t0, TC t1, t3, t); // t3 = <t0, <mc, t0>>
      liebra(na, TC t0, TC t2, t4, t); // t4 = <t0, <mc,  <mc, t0>>>

      FOR(i,na) { // t0 = t0 + 0.5 t1 + 1/12 (t2-t3) - 1/24 t4
        FUN(axpbypc)(1, t0[i],  1.0/ 2, t1[i], 0, t0[i]);
        FUN(axpbypc)(1, t0[i],  1.0/12, t2[i], 0, t0[i]);
        FUN(axpbypc)(1, t0[i], -1.0/12, t3[i], 0, t0[i]);
        FUN(axpbypc)(1, t0[i], -1.0/24, t4[i], 0, t0[i]);
      }
    }
    FOR(i,na) FUN(add)(mc[i], t0[i], mc[i]); // mc = mc + t0

    // check for convergence
    nrm = mnrm(na, TC t0)/nrm0;

    // avoid numerical oscillations around very small values
    if (nrm <= nrm_min2 || (conv && nrm >= nrm_))
      break;

    // assume convergence is ok, just refine
    if (nrm <= nrm_min1) conv = TRUE;

    nrm_ = nrm;
  }

  if (n > nmax)
    warn("logpb did not converged after %d iterations", nmax);
}

static inline void // mc = log(exp(ma) exp(mb)) with n <= 3 nested brackets (as in logpb)
bchpb (ssz_t na, const T *ma[], const T *mb[], T *mc[], T *t[], int n)
{
  // temporary damaps
  T **t1 = &t[3+0*na];
  T **t2 = &t[3+1*na];
  T **t3 = &t[3+2*na];
  T **t4 = &t[3+3*na];

  if (n >= 1) liebra(na, ma, mb   , t1, t); // t1 = <ma, mb>
  if (n >= 2) liebra(na, ma, TC t1, t2, t), // t2 = <ma, <ma, mb>>
              liebra(na, mb, TC t1, t3, t); // t3 = <mb, <ma, mb>>
  if (n >= 3) liebra(na, mb, TC t2, t4, t); // t4 = <mb, <ma, <ma, mb>>>

  FOR(i,na) { // mc = ma + mb + 0.5 t1 + 1/12 (t2-t3) - 1/24 t4 (mc written last)
    FUN(add)(ma[i], mb[i], mc[i]);
    if (n >= 1) FUN(axpbypc)(1, mc[i],  1.0/ 2, t1[i], 0, mc[i]);
    if (n >= 2) FUN(axpbypc)(1, mc[i],  1.0/12, t2[i], 0, mc[i]),
                FUN(axpbypc)(1, mc[i], -1.0/12, t3[i], 0, mc[i]);
    if (n >= 3) FUN(axpbypc)(1, mc[i], -1.0/24, t4[i], 0, mc[i]);
  }
}

// --- public -----------------------------------------------------------------o

void // compute M x = exp(:f(x;0):) x (eq. 32, 33 & 38 and inverse)
FUN(exppb) (ssz_t na, const T *ma[], ssz_t nb, const T *mb[], T *mc[])
{
  DBGFUN(->); assert(mb);
  ensure(na > 0 && nb > 0, "invalid map sizes (zero or negative sizes)");
  check_same_desc(na, ma);
  check_compat(nb, mb, NULL, mc);
  ensure(IS_COMPAT(*ma,*mb), "incompatibles GTPSA (descriptors differ)");
  const D *d = ma[0]->d;

  // handle aliasing
  mad_alloc_tmp(T*, mc_, nb);
  FOR(i,nb) mc_[i] = FUN(new)(mc[i], mad_tpsa_same);

  // temporaries
  const ord_t mo = FUN(mord)(nb, TC mc, FALSE);
  T *t[4]; FOR(i,4) t[i] = FUN(newd)(d, mo);

  // main call
  exppb(na, ma, nb, mb, mc_, t);

  // temporaries
  FOR(i,4) FUN(del)(t[i]);

  // copy back
  FOR(i,nb) {
    FUN(copy)(mc_[i], mc[i]);
    FUN(del )(mc_[i]);
  }
  mad_free_tmp(mc_);
  DBGFUN(<-);
}

void // compute log(M) x = exp(log(:f(x;0):)) x => f
FUN(logpb) (ssz_t na, const T *ma[], const T *mb[], T *mc[])
{
  DBGFUN(->);
  check_compat(na, ma, mb, mc);
  const D *d = ma[0]->d;
  const ord_t mo = FUN(mord)(na, TC mc, FALSE);

  // preserve coupled orders until the final copy
  mad_alloc_tmp(T*, mc_, na);
  FOR(i,na) mc_[i] = FUN(newd)(d, mo);

  // initial guess provided
  if (mb) FOR(i,na) FUN(copy)(mb[i], mc_[i]);

  // temporaries: 4 tpsa + 5 damap
  const int nt = 4+5*na;
  T *t[nt]; FOR(i,nt) t[i] = FUN(newd)(d, mo);

  // main call
  logpb(na, ma, mc_, t, 0);

  // temporaries
  FOR(i,nt) FUN(del)(t[i]);

  // copy back
  FOR(i,na) {
    FUN(copy)(mc_[i], mc[i]);
    FUN(del )(mc_[i]);
  }
  mad_free_tmp(mc_);
  DBGFUN(<-);
}

void
FUN(liebra) (ssz_t na, const T *ma[], const T *mb[], T *mc[])
{
  DBGFUN(->); assert(mb);
  check_compat(na, ma, mb, mc);
  const D *d = ma[0]->d;

  // handle aliasing
  mad_alloc_tmp(T*, mc_, na);
  FOR(i,na) mc_[i] = FUN(new)(mc[i], mad_tpsa_same);

  // temporaries: 3 tpsa
  const ord_t mo = FUN(mord)(na, TC mc, FALSE);
  T *t[3];
  FOR(i,3) t[i] = FUN(newd)(d, mo);

  // main call
  liebra(na, ma, mb, mc_, t);

  // temporaries
  FOR(i,3) FUN(del)(t[i]);

  // copy back
  FOR(i,na) {
    FUN(copy)(mc_[i], mc[i]);
    FUN(del )(mc_[i]);
  }
  mad_free_tmp(mc_);
  DBGFUN(<-);
}

void // compute exp(:c:) = exp(:a:) exp(:b:) => c (BCH, n <= 3 nested brackets)
FUN(bchpb) (ssz_t na, const T *ma[], const T *mb[], T *mc[], int n)
{
  DBGFUN(->); assert(mb);
  ensure(0 <= n && n <= 3, "invalid number of nested brackets %d (0..3)", n);
  check_compat(na, ma, mb, mc);
  const D *d = ma[0]->d;

  // temporaries: 3 tpsa + 0..4 damap (aliasing safe, mc written last)
  const ord_t mo = FUN(mord)(na, TC mc, FALSE);
  const int nt = 3+(n < 2 ? n : n+1)*na;
  T *t[nt]; FOR(i,nt) t[i] = FUN(newd)(d, mo);

  // main call
  bchpb(na, ma, mb, mc, t, n);

  // temporaries
  FOR(i,nt) FUN(del)(t[i]);
  DBGFUN(<-);
}

void
FUN(fgrad) (ssz_t na, const T *ma[], const T *b, T *c)
{
  assert(ma && b && c); DBGFUN(->);
  check_same_desc(na, TC ma);
  ensure(IS_COMPAT(*ma,b,c), "incompatibles GTPSA (descriptors differ)");

  T *r = b == c || is_aliased(c,na,ma) ? GET_TMPX(c) : c;

  // temporaries: 2 tpsa
  T *t[2];
  FOR(i,2) t[i] = FUN(new)(c, mad_tpsa_same);

  // main call
  fgrad(na, ma, b, r, t);

  // temporaries
  FOR(i,2) FUN(del)(t[i]);

  if (r != c) { FUN(copy)(r,c); REL_TMPX(r); }
  DBGFUN(<-);
}

void // compute G(x;0) = -J grad.f(x;0) (eq. 34),
FUN(vec2fld) (ssz_t nc, const T *a, T *mc[nc]) // pbbra
{
  assert(a && mc); DBGFUN(->);
  check_same_desc(nc, TC mc);
  ensure(IS_COMPAT(a,*mc), "incompatibles GTPSA (descriptors differ)");
  T *acp = is_aliased(a,nc,TC mc) ? GET_TMPX(a) : NULL;
  if (acp) { FUN(copy)(a,acp); a = acp; }
  const D *d = a->d;

  const ord_t mo = FUN(mord)(nc, TC mc, FALSE);
  T *t = FUN(newd)(d, MAX(mo,1));

  FOR(i,nc) {
    FUN(setvar)(t, 0, i+1, 0);
    FUN(poisbra)(a, t, mc[i], 0);
  }

  FUN(del)(t);
  if (acp) REL_TMPX(acp);
  DBGFUN(<-);
}

void // compute f(x;0) = \int_0^x J G(x';0) dx' = x^t J phi G(x;0) (eq. 34, 36 & 37)
FUN(fld2vec) (ssz_t na, const T *ma[na], T *c) // getpb
{
  assert(ma && c); DBGFUN(->);
  check_same_desc(na, ma);
  ensure(IS_COMPAT(*ma,c), "incompatibles GTPSA (descriptors differ)");

  if (!c->mo) { FUN(clear)(c); DBGFUN(<-); return; }
  T *r = is_aliased(c,na,ma) ? GET_TMPX(c) : c;
  FUN(clear)(r);

  T *t1 = FUN(new)(c, mad_tpsa_same);
  T *t2 = FUN(new)(c, mad_tpsa_same);

  FOR(i,na) {
    idx_t iv = i & 1 ? i : i+2;

    FUN(setvar)(t2, 0, iv, 0); // q_i -> p_i monomial, p_i -> q_i monomial
    FUN(mul)(ma[i], t2, t1);   // integrate by monomial of "paired" canon. var.
    FUN(sclord)(t1, t1, TRUE, FALSE); // scale coefs by orders, i.e. integ. var.

    (i & 1 ? FUN(add) : FUN(sub))(r, t1, r); // \sum p_i - q_i to c
  }

  FUN(del)(t2);
  FUN(del)(t1);
  if (r != c) { FUN(copy)(r,c); REL_TMPX(r); }
  DBGFUN(<-);
}

ord_t
FUN(mord) (ssz_t n, const T *t[], log_t hi)
{
  assert(t); DBGFUN(->);
  ord_t mx = 0;
  if (hi) { FOR(i,n) if (t[i]->hi > mx) mx = t[i]->hi; }
  else    { FOR(i,n) if (t[i]->mo > mx) mx = t[i]->mo; }
  DBGFUN(<-); return mx;
}

num_t
FUN(mnrm) (ssz_t na, const T *ma[])
{
  assert(ma); DBGFUN(->);
  num_t nrm = mnrm(na,ma);
  DBGFUN(<-); return nrm;
}

void // convert maps to another maps using tpsa conversion.
FUN(mconv) (ssz_t na, const T *ma[], ssz_t nc, T *mc[], ssz_t n, idx_t t2r_[], int pb)
{
  assert(ma && mc); DBGFUN(->);

  mad_alloc_tmp(T*, mc_, nc);
  FOR(i,nc) {
    mc_[i] = is_aliased(mc[i],na,ma) ? FUN(new)(mc[i],mad_tpsa_same) : mc[i];
    if (mc_[i] != mc[i]) FUN(copy)(mc[i],mc_[i]);
  }

  if (!t2r_) {
    ssz_t nn = MIN(na,nc);
    FOR(i,nn) FUN(convert)(ma[i], mc_[i], 0,0,0);
    goto ret;
  }

  FOR(i,MIN(n,na)) {
    idx_t ii = t2r_[i];
    if (ii < 0) continue; // discard var
    ensure(0 <= ii && ii < nc, "translation index out of range 0<= %d <%d", ii, nc);
    FUN(convert)(ma[i], mc_[ii], n, t2r_, pb);
    int ss = (ii-i)%2 * pb;
    if (ss == -1) FUN(scl)(mc_[ii], -1, mc_[ii]);
#if DEBUG_CONVERT
    printf("cvt: % 2d -> % d x % 2d [pb=% d]\n", i, ss, ii, pb);
#endif
  }
ret:
  FOR(i,nc) if (mc_[i] != mc[i]) {
    FUN(copy)(mc_[i],mc[i]); FUN(del)(mc_[i]);
  }
  mad_free_tmp(mc_);
  DBGFUN(<-);
}

// --- end --------------------------------------------------------------------o
