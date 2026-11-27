#ifndef MAD_DYNMAP_HPP
#define MAD_DYNMAP_HPP

/*
 o-----------------------------------------------------------------------------o
 |
 | Dynamic maps flows in mixed C/C++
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
  - Provide the flows of the dynamic maps (cflw, particles, damaps, parametric
    damaps) and the field of the multipoles, shared by the maps in C++
    (mad_dynmap.cpp, mad_synrad.cpp).

 o-----------------------------------------------------------------------------o
*/

// --- includes ---------------------------------------------------------------o

#include <type_traits>
#include "mad_tpsa.hpp"

extern "C" {
#include "mad_dynmap.h"
}

// --- types ------------------------------------------------------------------o

extern "C" {
enum { nmul_max=22, snm_max=(nmul_max+1)*(nmul_max+2)/2 };
}

template <typename M, typename MT=M::MT, typename MP=M::MP>
struct cflw { // must be identical to def of 3 variants in madl_etck.mad!!
  int knd, dbg;
  str_t name;

  // beam
  num_t pc, beta, betgam;
  int charge, echarge;

  // directions, path
  int sdir, edir, pdir, T, Tbak;

  // internal sine & cosine
  num_t sa, ca;

  // assembly body frame (exit position and orientation, sref included)
  bool asmb;
  num_t Va[3], Wa[9];

// start of polymorphic section

  // element data
  MP el, eld, elc, lrad;
  MP eh, ehd, ang, mang;

  // quad, solenoid, multipole, esptum, rfcav
  MP k1, ks, volt, freq, lag;
  MP ex, ey; // eseptum field
  int nbsl;
  num_t rfs;

  // RF multipoles (rfcav_kickn): phases per order, offsets to the phase of the voltage [rad] (nrfp = 0: pi)
  int   nrfp;
  num_t pnl[nmul_max];
  num_t psl[nmul_max];

  // fringes
  int frng, fmax;
  MP e, h, a, fint, hgap, f1, f2;

  // patches, misalignments & tilt
  bool rot, trn;
  MP dx,   dy,   ds;
  MP dthe, dphi, dpsi, tlt;

  // multipoles
  int nmul;
  MP  knl[nmul_max];
  MP  ksl[nmul_max];

  // curved multipoles
  int snm;
  MP  bfx[snm_max];
  MP  bfy[snm_max];

  // synchrotron radiation (mad_synrad.cpp): pole faces, slices, Lienard factor, outputs
  MP     e1, e2;
  int    nsl;
  num_t  crad;
  num_t *srad;

  // particles/damaps/parametric_damaps (must be last!!)
  int npar;
  MT **par;
  num_t *rfdf;
};

struct par_t { // particles
  // traits
  using T  = num_t;         // type of variables  in maps (num_t  or tpsa)
  using P  = num_t;         // type of parameters in maps (num_t  or tpsa)
  using R  = num_t&;        // type of prms refs  in maps (num_t  or tpsa_ref)
  using A  = num_t*;        // type of prms array in maps (num_t& or tpsa_refs)
  using MT = num_t;         // type of variables  in mflw (num_t  or tpsa_t*)
  using MP = num_t;         // type of parameters in mflw (num_t  or tpsa_t*)
  // ctor
  par_t(struct cflw<par_t> &m, int i)
    : x(m.par[i][0]), px(m.par[i][1]),
      y(m.par[i][2]), py(m.par[i][3]),
      t(m.par[i][4]), pt(m.par[i][5]) {}
  // members
  num_t &x, &px, &y, &py, &t, &pt;
};

struct map_t { // damaps
  // traits
  using T  = mad::tpsa;     // type of variables  in maps (num_t  or tpsa)
  using P  = num_t;         // type of parameters in maps (num_t  or tpsa)
  using R  = num_t&;        // type of prms refs  in maps (num_t  or tpsa_ref)
  using A  = num_t*;        // type of prms array in maps (num_t& or tpsa_refs)
  using MT = tpsa_t*;       // type of variables  in mflw (num_t  or tpsa_t*)
  using MP = num_t;         // type of parameters in mflw (num_t  or tpsa_t*)
  // ctor
  map_t(struct cflw<map_t> &m, int i)
    : x(m.par[i][0]), px(m.par[i][1]),
      y(m.par[i][2]), py(m.par[i][3]),
      t(m.par[i][4]), pt(m.par[i][5]) {}
  // members
  mad::tpsa_ref x, px, y, py, t, pt;
};

struct prm_t { // parametric damaps
  // traits
  using T  = mad::tpsa;     // type of variables  in maps (num_t  or tpsa)
  using P  = mad::tpsa;     // type of parameters in maps (num_t  or tpsa)
  using R  = mad::tpsa_ref; // type of prms refs  in maps (num_t  or tpsa_ref)
  using A  = mad::tpsa_refs;// type of prms array in maps (num_t& or tpsa_refs)
  using MT = tpsa_t*;       // type of variables  in mflw (num_t  or tpsa_t*)
  using MP = tpsa_t*;       // type of parameters in mflw (num_t  or tpsa_t*)
  // ctor
  prm_t(struct cflw<prm_t> &m, int i)
    : x(m.par[i][0]), px(m.par[i][1]),
      y(m.par[i][2]), py(m.par[i][3]),
      t(m.par[i][4]), pt(m.par[i][5]) {}
  // members
  mad::tpsa_ref x, px, y, py, t, pt;
};

extern "C" {
union cflw_x {
  struct cflw<par_t> rflw;
  struct cflw<map_t> tflw;
  struct cflw<prm_t> pflw;
};
} // extern "C"

// --- multipoles -------------------------------------------------------------o

template <typename M, typename T=M::T, typename V, typename R=M::R>
inline void bxby (const cflw<M> &m, const V &x, const V &y, T &bx, T &by)
{
  bx = R(m.ksl[m.nmul-1]);
  by = R(m.knl[m.nmul-1]);

  if (m.nmul > 1) {
    T byt(by);
    RFOR(i,m.nmul-1) {
      byt = by*x - bx*y + R(m.knl[i]);
      bx  = by*y + bx*x + R(m.ksl[i]);
      by  = byt;
    }
  }
}

template <typename M, typename T=M::T, typename V, typename R=M::R>
inline void bxbyh (const cflw<M> &m, const V &x, const V &y, T &bx, T &by)
{
  T btx(bx), bty(by);

  int k = -1;
  bx = 0., by = 0.;
  RFOR(i,m.snm) {
    btx = 0., bty = 0.;

    RFOR(j,m.snm-i-1) { ++k; // must skip the first iteration
      btx = (btx + R(m.bfx[k])) * y;
      bty = (bty + R(m.bfy[k])) * y;
    }

    ++k;
    bx = (bx + btx + R(m.bfx[k])) * x;
    by = (by + bty + R(m.bfy[k])) * x;
  }

  btx = 0., bty = 0.;
  RFOR(i,m.snm) { ++k;
    btx = (btx + R(m.bfx[k])) * y;
    bty = (bty + R(m.bfy[k])) * y;
  }

  bx += btx + R(m.bfx[k+1]); // better to enforce associativity in Lua.
  by += bty + R(m.bfy[k+1]);
}

// --- end --------------------------------------------------------------------o

#endif // MAD_DYNMAP_HPP
