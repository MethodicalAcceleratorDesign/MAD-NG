#ifndef MAD_TMAT_HPP
#define MAD_TMAT_HPP

/*
 o-----------------------------------------------------------------------------o
 |
 | Small 3-vectors and 3x3 matrices of numbers or tpsa (C++ side of madl_tmat)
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

  Purpose:
  - Same operations as madl_tmat.mad, generic in P = num_t or mad::tpsa.
  - A tpsa has no default constructor and cannot be returned by value, hence the
    objects are built from a prototype (only its shape is used) and the results
    are written in an output argument, which must not alias the inputs.

 o-----------------------------------------------------------------------------o
 */

#include "mad_tpsa.hpp"

// GCC fuses a*b+c*d in double (-mfma) while the Lua maps do not: the exit closure must give
// the same bits in both, so contraction is off for the code written with plain doubles.
#if defined(__GNUC__) && !defined(__clang__)
#define MAD_NOFMA __attribute__((optimize("fp-contract=off")))
#else
#define MAD_NOFMA
#endif

// --- types ------------------------------------------------------------------o

template <typename P>
struct vec3 {
  explicit vec3(const P &p) : a{P(p), P(p), P(p)} {}
  P a[3];
};

template <typename P>
struct mat3 { // row major
  explicit mat3(const P &p) : a{P(p), P(p), P(p), P(p), P(p), P(p), P(p), P(p), P(p)} {}
  P a[9];
};

// --- vectors ----------------------------------------------------------------o

template <typename P> MAD_NOFMA
inline void vec_set (vec3<P> &r, num_t x, num_t y, num_t z)
{ r.a[0] = x; r.a[1] = y; r.a[2] = z; }

template <typename P> MAD_NOFMA
inline void vec_add (vec3<P> &r, const vec3<P> &x, const vec3<P> &y)
{ r.a[0] = x.a[0]+y.a[0]; r.a[1] = x.a[1]+y.a[1]; r.a[2] = x.a[2]+y.a[2]; }

template <typename P> MAD_NOFMA
inline void vec_sub (vec3<P> &r, const vec3<P> &x, const vec3<P> &y)
{ r.a[0] = x.a[0]-y.a[0]; r.a[1] = x.a[1]-y.a[1]; r.a[2] = x.a[2]-y.a[2]; }

// --- matrices ---------------------------------------------------------------o

template <typename P> MAD_NOFMA
inline void mat_eye (mat3<P> &r)
{ for (int i=0; i<9; i++) r.a[i] = (i%4 == 0) ? 1.0 : 0.0; }

// standard rotations
template <typename P> MAD_NOFMA
inline void mat_rotx (mat3<P> &r, const P &ang)
{
  P c=cos(ang), s=sin(ang);
  r.a[0] = 1.0; r.a[1] = 0.0; r.a[2] = 0.0;
  r.a[3] = 0.0; r.a[4] = c  ; r.a[5] =-s  ;
  r.a[6] = 0.0; r.a[7] = s  ; r.a[8] = c  ;
}

template <typename P> MAD_NOFMA
inline void mat_roty (mat3<P> &r, const P &ang)
{
  P c=cos(ang), s=sin(ang);
  r.a[0] = c  ; r.a[1] = 0.0; r.a[2] = s  ;
  r.a[3] = 0.0; r.a[4] = 1.0; r.a[5] = 0.0;
  r.a[6] =-s  ; r.a[7] = 0.0; r.a[8] = c  ;
}

template <typename P> MAD_NOFMA
inline void mat_rotz (mat3<P> &r, const P &ang)
{
  P c=cos(ang), s=sin(ang);
  r.a[0] = c  ; r.a[1] =-s  ; r.a[2] = 0.0;
  r.a[3] = s  ; r.a[4] = c  ; r.a[5] = 0.0;
  r.a[6] = 0.0; r.a[7] = 0.0; r.a[8] = 1.0;
}

// Ry(ay)*Rx(ax)*Rz(az), or its transpose if inv
template <typename P> MAD_NOFMA
inline void mat_rotzxy (mat3<P> &r, const P &ax, const P &ay, const P &az, bool inv)
{
  P sx=sin(ax), cx=cos(ax), sy=sin(ay), cy=cos(ay), sz=sin(az), cz=cos(az);
  P a=cy*cz+sz*sy*sx, b=-cy*sz+cz*sy*sx, c= sy*cx;
  P d=sz*cx         , e= cz*cx         , f=-sx;
  P g=-sy*cz+sz*cy*sx, h=sy*sz+cz*cy*sx, i= cy*cx;

  if (!inv) {
    r.a[0] = a; r.a[1] = b; r.a[2] = c;
    r.a[3] = d; r.a[4] = e; r.a[5] = f;
    r.a[6] = g; r.a[7] = h; r.a[8] = i;
  } else {
    r.a[0] = a; r.a[1] = d; r.a[2] = g;
    r.a[3] = b; r.a[4] = e; r.a[5] = h;
    r.a[6] = c; r.a[7] = f; r.a[8] = i;
  }
}

// r = A*x
template <typename P> MAD_NOFMA
inline void mat_mulv (vec3<P> &r, const mat3<P> &A, const vec3<P> &x)
{
  r.a[0] = A.a[0]*x.a[0]+A.a[1]*x.a[1]+A.a[2]*x.a[2];
  r.a[1] = A.a[3]*x.a[0]+A.a[4]*x.a[1]+A.a[5]*x.a[2];
  r.a[2] = A.a[6]*x.a[0]+A.a[7]*x.a[1]+A.a[8]*x.a[2];
}

// r = A^t*x
template <typename P> MAD_NOFMA
inline void mat_tmulv (vec3<P> &r, const mat3<P> &A, const vec3<P> &x)
{
  r.a[0] = A.a[0]*x.a[0]+A.a[3]*x.a[1]+A.a[6]*x.a[2];
  r.a[1] = A.a[1]*x.a[0]+A.a[4]*x.a[1]+A.a[7]*x.a[2];
  r.a[2] = A.a[2]*x.a[0]+A.a[5]*x.a[1]+A.a[8]*x.a[2];
}

// r = A*B
template <typename P> MAD_NOFMA
inline void mat_mul (mat3<P> &r, const mat3<P> &A, const mat3<P> &B)
{
  for (int i=0; i<9; i+=3) for (int j=0; j<3; j++)
    r.a[i+j] = A.a[i]*B.a[j] + A.a[i+1]*B.a[3+j] + A.a[i+2]*B.a[6+j];
}

// r = A^t*B
template <typename P> MAD_NOFMA
inline void mat_tmul (mat3<P> &r, const mat3<P> &A, const mat3<P> &B)
{
  for (int i=0; i<3; i++) for (int j=0; j<3; j++)
    r.a[3*i+j] = A.a[i]*B.a[j] + A.a[3+i]*B.a[3+j] + A.a[6+i]*B.a[6+j];
}

// r = A*B^t
template <typename P> MAD_NOFMA
inline void mat_mult (mat3<P> &r, const mat3<P> &A, const mat3<P> &B)
{
  for (int i=0; i<9; i+=3) for (int j=0; j<9; j+=3)
    r.a[i+j/3] = A.a[i]*B.a[j] + A.a[i+1]*B.a[j+1] + A.a[i+2]*B.a[j+2];
}

// --- end --------------------------------------------------------------------o

#endif // MAD_TMAT_HPP
