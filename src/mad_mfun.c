/*
 o-----------------------------------------------------------------------------o
 |
 | Matrix functions module implementation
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

#include <math.h>
#include <float.h>
#include <assert.h>

#include "mad_cst.h"
#include "mad_log.h"
#include "mad_mem.h"
#include "mad_num.h"
#include "mad_vec.h"
#include "mad_mat.h"

// --- implementation ---------------------------------------------------------o

#define CHKXR  assert( x && r )

// 1-norm: max column sum of moduli

static inline num_t
mat_norm1 (const num_t x[], ssz_t n)
{
  num_t nrm = 0;
  FOR(j,n) { num_t s = 0; FOR(i,n) s += fabs(x[i*n+j]); nrm = MAX(nrm, s); }
  return nrm;
}

static inline num_t
cmat_norm1 (const cpx_t x[], ssz_t n)
{
  num_t nrm = 0;
  FOR(j,n) { num_t s = 0; FOR(i,n) s += cabs(x[i*n+j]); nrm = MAX(nrm, s); }
  return nrm;
}

// -- exponential -------------------------------------------------------------o

// scaling and squaring with Pade [13/13] approximant (Higham 2005, as expm)
// exp(x) = exp(x/2^s)^(2^s), exp(a) = q(a)^-1 p(a), q(a) = p(-a) = v-u, p(a) = v+u

static const num_t pade13[14] = {
  64764752532480000., 32382376266240000., 7771770303897600., 1187353796428800.,
  129060195264000., 10559470521600., 670442572800., 33522128640., 1323241920.,
  40840800., 960960., 16380., 182., 1. };

static const num_t theta13 = 5.371920351148152;

static inline int
expm_scal (num_t nrm)                                // s with nrm/2^s <= theta13
{
  int s = 0;
  if (nrm > theta13) frexp(nrm/theta13, &s);
  return s;
}

int
mad_mat_expm (const num_t x[], num_t r[], ssz_t n)
{
  CHKXR; ensure(n>0, "invalid matrix sizes %d", n);
  const num_t *b = pade13;
  ssz_t nn = n*n;
  int s = expm_scal(mat_norm1(x, n));
  mad_alloc_tmp(num_t, w, 7*nn);
  num_t *a=w, *a2=w+nn, *a4=w+2*nn, *a6=w+3*nn, *u=w+4*nn, *v=w+5*nn, *t=w+6*nn;

  mad_vec_muln(x, ldexp(1,-s), a, nn);
  mad_mat_mul (a , a , a2, n, n, n);
  mad_mat_mul (a2, a2, a4, n, n, n);
  mad_mat_mul (a4, a2, a6, n, n, n);

  FOR(i,nn) t[i] = b[13]*a6[i] + b[11]*a4[i] + b[9]*a2[i];
  mad_mat_mul(a6, t, u, n, n, n);
  FOR(i,nn) u[i] += b[7]*a6[i] + b[5]*a4[i] + b[3]*a2[i];
  FOR(i,n ) u[i*n+i] += b[1];
  mad_mat_mul(a, u, t, n, n, n);                       // u = a*(...) in t

  FOR(i,nn) u[i] = b[12]*a6[i] + b[10]*a4[i] + b[8]*a2[i];
  mad_mat_mul(a6, u, v, n, n, n);
  FOR(i,nn) v[i] += b[6]*a6[i] + b[4]*a4[i] + b[2]*a2[i];
  FOR(i,n ) v[i*n+i] += b[0];

  FOR(i,nn) u[i] = v[i]+t[i], v[i] -= t[i];          // p = v+u, q = v-u
  int rank = mad_mat_div(u, v, r, n, n, n, DBL_EPSILON); // r = p/q (p, q commute)
  FOR(k,s) mad_mat_mul(r, r, r, n, n, n);            // squaring

  mad_free_tmp(w);
  if (rank < n) warn("Expm: singular Pade denominator (rank %d < %d)", rank, n);
  return rank < n;
}

int
mad_cmat_expm (const cpx_t x[], cpx_t r[], ssz_t n)
{
  CHKXR; ensure(n>0, "invalid matrix sizes %d", n);
  const num_t *b = pade13;
  ssz_t nn = n*n;
  int s = expm_scal(cmat_norm1(x, n));
  mad_alloc_tmp(cpx_t, w, 7*nn);
  cpx_t *a=w, *a2=w+nn, *a4=w+2*nn, *a6=w+3*nn, *u=w+4*nn, *v=w+5*nn, *t=w+6*nn;

  mad_cvec_muln(x, ldexp(1,-s), a, nn);
  mad_cmat_mul (a , a , a2, n, n, n);
  mad_cmat_mul (a2, a2, a4, n, n, n);
  mad_cmat_mul (a4, a2, a6, n, n, n);

  FOR(i,nn) t[i] = b[13]*a6[i] + b[11]*a4[i] + b[9]*a2[i];
  mad_cmat_mul(a6, t, u, n, n, n);
  FOR(i,nn) u[i] += b[7]*a6[i] + b[5]*a4[i] + b[3]*a2[i];
  FOR(i,n ) u[i*n+i] += b[1];
  mad_cmat_mul(a, u, t, n, n, n);                      // u = a*(...) in t

  FOR(i,nn) u[i] = b[12]*a6[i] + b[10]*a4[i] + b[8]*a2[i];
  mad_cmat_mul(a6, u, v, n, n, n);
  FOR(i,nn) v[i] += b[6]*a6[i] + b[4]*a4[i] + b[2]*a2[i];
  FOR(i,n ) v[i*n+i] += b[0];

  FOR(i,nn) u[i] = v[i]+t[i], v[i] -= t[i];          // p = v+u, q = v-u
  int rank = mad_cmat_div(u, v, r, n, n, n, DBL_EPSILON); // r = p/q (p, q commute)
  FOR(k,s) mad_cmat_mul(r, r, r, n, n, n);           // squaring

  mad_free_tmp(w);
  if (rank < n) warn("Expm: singular Pade denominator (rank %d < %d)", rank, n);
  return rank < n;
}

// -- square root -------------------------------------------------------------o

// Denman-Beavers iteration with determinant scaling (Higham 2008, ch 6.3),
// y -> sqrt(x), z -> sqrt(x)^-1, principal square root (no eigenvalue on R-)

static int
cmat_sqrtm (const cpx_t x[], cpx_t r[], ssz_t n)
{
  ssz_t nn = n*n;
  mad_alloc_tmp(cpx_t, w, 4*nn);
  cpx_t *y=w, *z=w+nn, *yi=w+2*nn, *ti=w+3*nn;
  num_t tol = 10*n*DBL_EPSILON, err = 1, erp = 1, nrm;
  int info = 1, scl = 1;

  mad_cvec_copy(x, y, nn);
  mad_cmat_eye (z, 1, n, n, n);

  for (int k=0; k < 100; k++) {
    num_t mu = 1;
    if (scl) {                                       // determinant scaling
      cpx_t dy, dz;
      mad_cmat_det(y, &dy, n); mad_cmat_det(z, &dz, n);
      num_t d = cabs(dy*dz);
      if (d > 0 && isfinite(d)) mu = pow(d, -0.5/n);
    }
    if (mad_cmat_invn(y, 1/mu, yi, n, n, DBL_EPSILON) < n ||
        mad_cmat_invn(z, 1/mu, ti, n, n, DBL_EPSILON) < n) break; // singular
    err = 0, nrm = 0;
    FOR(i,nn) {
      cpx_t yn = 0.5*(mu*y[i] + ti[i]);
      z[i] = 0.5*(mu*z[i] + yi[i]);
      err += cabs(yn-y[i]), nrm += cabs(yn), y[i] = yn;
    }
    err /= nrm;
    if (err <= tol || (err < 1e-8 && err >= erp)) { info = 0; break; }
    scl = err > 1e-2, erp = err;                     // scale only far from convergence
  }

  mad_cvec_copy(y, r, nn);
  mad_free_tmp(w);
  return info;
}

int // 1 if no convergence (e.g. singular matrix or eigenvalue on R-)
mad_cmat_sqrtm (const cpx_t x[], cpx_t r[], ssz_t n)
{
  CHKXR; ensure(n>0, "invalid matrix sizes %d", n);
  return cmat_sqrtm(x, r, n);
}

// -- logarithm ---------------------------------------------------------------o

// inverse scaling and squaring: log(x) = 2^k log(x^(1/2^k)) with |x^(1/2^k)-1| <= 0.9,
// log(1+y) = int_0^1 y (1+t y)^-1 dt by Gauss-Legendre (Pade [m/m] approximant)

enum { glm = 20 };                                   // error ~ 6.3^(-2 glm) for |y| <= 0.9

static void
gauleg (num_t t[glm], num_t w[glm])                  // nodes and weights on [0,1]
{
  FOR(i,glm) {
    num_t z = cos(M_PI*(i+0.75)/(glm+0.5)), z1, pp;
    do {
      num_t p1 = 1, p2 = 0;
      FOR(j,1,glm+1) { num_t p3 = p2; p2 = p1; p1 = ((2*j-1)*z*p2-(j-1)*p3)/j; }
      pp = glm*(z*p1-p2)/(z*z-1), z1 = z, z = z1-p1/pp;
    } while (fabs(z-z1) > 1e-15);
    t[i] = 0.5*(1-z), w[i] = 1/((1-z*z)*pp*pp);
  }
}

int // 1 if no convergence (e.g. singular matrix or eigenvalue on R-)
mad_cmat_logm (const cpx_t x[], cpx_t r[], ssz_t n)
{
  CHKXR; ensure(n>0, "invalid matrix sizes %d", n);
  ssz_t nn = n*n;
  mad_alloc_tmp(cpx_t, w, 3*nn);
  cpx_t *y=w, *q=w+nn, *t=w+2*nn;
  int info = 0, k = 0;

  mad_cvec_copy(x, y, nn);
  for (;;) {                                         // y = x^(1/2^k)-1, |y| <= 0.9
    // Measure y-I on a scratch copy: subtracting and adding I loses
    // small diagonal entries before the next square root.
    mad_cvec_copy(y, q, nn);
    FOR(i,n) q[i*n+i] -= 1;
    if (cmat_norm1(q, n) <= 0.9) {
      mad_cvec_copy(q, y, nn);
      break;
    }
    if (k == 64 || (info = cmat_sqrtm(y, y, n))) { info = 1; goto finalize; }
    k++;
  }

  num_t gt[glm], gw[glm];
  gauleg(gt, gw);
  mad_cvec_fill(0, r, nn);
  FOR(j,glm) {                                       // r += w_j y (1+t_j y)^-1
    FOR(i,nn) q[i] = gt[j]*y[i];
    FOR(i,n ) q[i*n+i] += 1;
    if (mad_cmat_div(y, q, t, n, n, n, DBL_EPSILON) < n) { info = 1; goto finalize; }
    FOR(i,nn) r[i] += gw[j]*t[i];
  }
  mad_cvec_muln(r, ldexp(1,k), r, nn);

finalize:
  mad_free_tmp(w);
  return info;
}

// --- end --------------------------------------------------------------------o
