/*
 o-----------------------------------------------------------------------------o
 |
 | Synchrotron radiation maps implementation in mixed C/C++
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
  - Provide the damping kick of the synchrotron radiation for the damaps, same
    physics as srad_damp with radiate="damping" in madl_synrad.mad (the Lua maps
    remain for the particles, the photons and the steps of tpsa weight lw).
  - Standard interface of the C/C++ maps (mad_trk_xxx_[tp], see mad_dynmap.h):
    the element attributes are those of the C/C++ flow, parameters (tpsa) in
    the 'p' flow, the radiation attributes e1, e2, nsl, crad set by the Lua.

 o-----------------------------------------------------------------------------o
*/

// --- includes ---------------------------------------------------------------o

#include <algorithm>
#include <cctype>
#include "mad_dynmap.hpp"
#include "mad_tmat.hpp" // MAD_NOFMA

extern "C" {
#include "mad_synrad.h"
}

// --- implementation ---------------------------------------------------------o

using namespace mad;

// relative energy lost rfac by the particle of momenta px, py, pt at x, y over
// the half slice aelw in the field bx, by, bz [1/m] (the three without edir, only
// their relative signs matter), sc = bsol*charge/2 (bsol = bz*edir):
//   rfac = crad (beta0 dp1)^2 (1 + beta0 pt) h2 hlw, dp1 = |p|/p0,
//   h2   = |B - (B.e) e|^2 charge^2, curvature^2 x dp1^2 (e direction of motion),
//   hlw  = path/dp1 over aelw, with the reference curvature eh and the wedge of
//          the pole face e (tan) on the side es, along the direction of motion.
// h2 is |B|^2 - (B.e)^2 for a transverse field (no cancellation: B.e is small),
// and the sum of the squared components with a solenoid (B.e ~ |B|).
// returns false without radiation (h2 = 0).

template <typename M, typename T=M::T, typename P=M::P, typename V, typename W>
inline bool srad_rfac (const cflw<M> &m, const T &bx, const T &by, const P &bz, const P &sc,
                       const V &x, const V &y, const W &px, const W &py, const W &pt,
                       const P &aelw, const P &e, int es, const P &eh, num_t crad,
                       T &dp1, T &rfac, num_t *out)
{
  T d2(1 + (2/m.beta)*pt + sqr(pt));
  T npx(x), npy(x), h2(x);

  dp1 = sqrt(d2);
  npx = px, npy = py;
  if (fchk(sc, 0.0)) { npx += sc*y; npy -= sc*x; }

  T npz(sqrt(d2 - sqr(npx) - sqr(npy)));

  if (!fchk(bz, 0.0)) {
    h2 = sqr(bx) + sqr(by) - sqr(bx*npx + by*npy)/d2;
  } else {
    T _dp1(inv(dp1));
    T ex(npx*_dp1), ey(npy*_dp1), ez(npz*_dp1);
    T be(bx*ex + by*ey + bz*ez);
    h2 = sqr(bx - be*ex) + sqr(by - be*ey) + sqr(bz - be*ez);
  }
  h2 *= sqr((num_t)m.charge);

  if (out) {
    out[mad_srad_dp1] = dp1[0];
    out[mad_srad_h2 ] = 0;
  }
  if (h2.isnul()) { rfac = 0.; return false; }

  T hlw(aelw*(1 + (eh*m.edir)*x)/npz);
  if (fchk(e, 0.0)) hlw -= (e*m.edir)*x/(npz - (es*m.edir*e)*npx);

  if (out) {
    out[mad_srad_h2 ] = h2 [0];
    out[mad_srad_npx] = npx[0];
    out[mad_srad_npy] = npy[0];
    out[mad_srad_npz] = npz[0];
    out[mad_srad_hlw] = hlw[0];
  }

  rfac = (crad*sqr(m.beta))*d2*(1 + m.beta*pt)*h2*hlw;
  return true;
}

// damping kick of the damaps at the slice boundary is (0..nsl) after or before a
// step of weight lw: pt -= rfac, px and py scaled with |p| (kinetic momenta with a
// solenoid). Backward (sdir < 0), the kick is the exact inverse of the forward
// one: its input momenta by fixed point on the forward kick. The attributes are
// those of srad_damp in madl_synrad.mad: the field of the multipoles over el
// (lrad, the chord body of a straight bend), the pole face of the boundary (e1 at
// is = 0, e2 at is = nsl, tan of the wedge to the chord frame if straight), the
// solenoid ks. out (if any): 7 scalars per damap (mad_srad_nout).

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
MAD_NOFMA // scalar dp1, ndp1 (tapering) as the Lua map
inline void srad_damp (cflw<M> &m, num_t lw, int is)
{
  P el(R(m.lrad)), aelw(R(m.lrad)), e(R(m.lrad)), eh(R(m.lrad)), bz(R(m.lrad)),
    bsol(R(m.lrad)), sc(R(m.lrad)); // shape of the parameters (no copy)
  int es = 0;

  // half slice length (straight bend: knl over the chord body)
  el = R(m.lrad);
  if (fchk(R(m.eld), 0.0)) { el = R(m.el); if (fval(el) < 0) el = -el; }
  aelw = el*lw;
  if (fval(aelw) < 0) aelw = -aelw;
  aelw = aelw*0.5;

  // pole face at the slice boundary (tan of the wedge to the chord frame if straight)
  e = 0.;
  if      (is == 0    ) e = R(m.e1), es =  1;
  else if (is == m.nsl) e = R(m.e2), es = -1;
  eh = R(m.eh);
  if (!fchk(eh, 0.0) && fchk(e, 0.0)) {
    if (m.pdir) e = 0.; else e = e - R(m.mang)/2;
  }
  if (fchk(e, 0.0)) e = tan(e);

  // solenoid (field without edir as bx, by; bsol = ks*edir for the momenta)
  bz   = R(m.ks);
  bsol = bz*m.edir;
  sc   = 0.5*bsol*m.charge;

  num_t lout[mad_srad_nout];

  FOR(i,m.npar) {
    M p(m,i);
    num_t *out = m.srad ? m.srad + i*mad_srad_nout : lout;
    T bx(p.x), by(p.x);

    if      (m.snm  > 0) bxbyh(m, p.x, p.y, bx, by);
    else if (m.nmul > 0) bxby (m, p.x, p.y, bx, by);
    else                 bx = 0., by = 0.;

    if (bx.isnul() && by.isnul() && !fchk(bsol, 0.0)) {
      out[mad_srad_dp1] = out[mad_srad_ndp1] =
        std::sqrt(1 + (2/m.beta)*p.pt[0] + p.pt[0]*p.pt[0]);
      out[mad_srad_h2 ] = 0;
      continue;
    }

    bx /= el, by /= el;

    T dp1(p.x), rfac(p.x);
    if (!srad_rfac(m, bx, by, bz, sc, p.x, p.y, p.px, p.py, p.pt,
                   aelw, e, es, eh, m.crad, dp1, rfac, out)) {
      out[mad_srad_ndp1] = out[mad_srad_dp1];
      continue;
    }

    if (m.sdir > 0) { // forward
      p.pt -= rfac;

      T ndp1(sqrt(1 + (2/m.beta)*p.pt + sqr(p.pt)));
      T pfac(ndp1/dp1);

      if (fchk(sc, 0.0)) {
        T ky((sc*p.y)*(pfac-1)), kx((sc*p.x)*(pfac-1));
        p.px = p.px*pfac + ky;
        p.py = p.py*pfac - kx;
      } else {
        p.px *= pfac;
        p.py *= pfac;
      }
      out[mad_srad_ndp1] = ndp1[0];

    } else {          // backward
      T pt0(p.x), px0(p.x), py0(p.x), ptk(p.x), pfac(p.x), dp0(p.x);
      const int nmax = std::max(10, (int)p.pt.mo()+1);
      bool more = true;

      ptk = p.pt;
      for (int n=0; more && n < nmax; ++n) {
        pt0  = p.pt + rfac;
        pfac = dp1/sqrt(1 + (2/m.beta)*pt0 + sqr(pt0));
        more = !mad_tpsa_equ(pt0.ptr(), ptk.ptr(), 1e-17);
        if (fchk(sc, 0.0)) {
          px0 = (p.px - (sc*p.y)*(pfac-1))/pfac;
          py0 = (p.py + (sc*p.x)*(pfac-1))/pfac;
        } else {
          px0 = p.px/pfac;
          py0 = p.py/pfac;
        }
        if (more) {
          srad_rfac(m, bx, by, bz, sc, p.x, p.y, px0, py0, pt0,
                    aelw, e, es, eh, m.crad, dp0, rfac, nullptr);
          ptk = pt0;
        }
      }
      p.px = px0, p.py = py0, p.pt = pt0;
      out[mad_srad_ndp1] = std::sqrt(1 + (2/m.beta)*pt0[0] + pt0[0]*pt0[0]);
    }
  }
}

// --- interface --------------------------------------------------------------o

void mad_trk_srad_damp_t (mflw_t *m, num_t lw, int is)
{
  assert(m && tolower(m->tflw.knd) == 't');
  srad_damp<map_t>(m->tflw, lw, is);
}

void mad_trk_srad_damp_p (mflw_t *m, num_t lw, int is)
{
  assert(m && tolower(m->pflw.knd) == 'p');
  srad_damp<prm_t>(m->pflw, lw, is);
}

// --- end --------------------------------------------------------------------o
