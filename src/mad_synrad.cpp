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
    physics as srad_kick with radiate="damping" in madl_synrad.mad (the Lua maps
    remain for the particles, the photons and the parameters given as tpsa).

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

template <typename M, typename T=M::T, typename V, typename W>
inline bool srad_rfac (const cflw<M> &m, const T &bx, const T &by, num_t bz, num_t sc,
                       const V &x, const V &y, const W &px, const W &py, const W &pt,
                       num_t aelw, num_t e, num_t es, num_t eh, num_t crad,
                       T &dp1, T &rfac, num_t *out)
{
  T d2(1 + (2/m.beta)*pt + sqr(pt));
  T npx(x), npy(x), h2(x);

  dp1 = sqrt(d2);
  npx = px, npy = py;
  if (sc != 0) { npx += sc*y; npy -= sc*x; }

  T npz(sqrt(d2 - sqr(npx) - sqr(npy)));

  if (bz == 0) {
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
  if (e != 0) hlw -= (e*m.edir)*x/(npz - (es*m.edir*e)*npx);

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

// damping kick of the damap i: pt -= rfac, px and py scaled with |p| (kinetic
// momenta with a solenoid). Backward (sdir < 0), the kick is the exact inverse
// of the forward one: its input momenta by fixed point on the forward kick.

template <typename M, typename T=M::T> MAD_NOFMA // scalar dp1, ndp1 (tapering) as the Lua map
inline void srad_damp (cflw<M> &m, int i, num_t aelw, num_t el, num_t e,
                       num_t es, num_t eh, num_t bsol, num_t crad, num_t *out)
{
  M p(m,i);
  T bx(p.x), by(p.x);
  const num_t sc = 0.5*bsol*m.charge;
  const num_t bz = bsol*m.edir; // field without edir as bx, by (bsol = ks*edir)

  if      (m.snm  > 0) bxbyh(m, p.x, p.y, bx, by);
  else if (m.nmul > 0) bxby (m, p.x, p.y, bx, by);
  else                 bx = 0., by = 0.;

  if (bx.isnul() && by.isnul() && bsol == 0) {
    out[mad_srad_dp1] = out[mad_srad_ndp1] =
      std::sqrt(1 + (2/m.beta)*p.pt[0] + p.pt[0]*p.pt[0]);
    out[mad_srad_h2 ] = 0;
    return;
  }

  bx /= el, by /= el;

  T dp1(p.x), rfac(p.x);
  if (!srad_rfac(m, bx, by, bz, sc, p.x, p.y, p.px, p.py, p.pt,
                 aelw, e, es, eh, crad, dp1, rfac, out)) {
    out[mad_srad_ndp1] = out[mad_srad_dp1];
    return;
  }

  if (m.sdir > 0) { // forward
    p.pt -= rfac;

    T ndp1(sqrt(1 + (2/m.beta)*p.pt + sqr(p.pt)));
    T pfac(ndp1/dp1);

    if (sc != 0) {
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
      if (sc != 0) {
        px0 = (p.px - (sc*p.y)*(pfac-1))/pfac;
        py0 = (p.py + (sc*p.x)*(pfac-1))/pfac;
      } else {
        px0 = p.px/pfac;
        py0 = p.py/pfac;
      }
      if (more) {
        srad_rfac(m, bx, by, bz, sc, p.x, p.y, px0, py0, pt0,
                  aelw, e, es, eh, crad, dp0, rfac, nullptr);
        ptk = pt0;
      }
    }
    p.px = px0, p.py = py0, p.pt = pt0;
    out[mad_srad_ndp1] = std::sqrt(1 + (2/m.beta)*pt0[0] + pt0[0]*pt0[0]);
  }
}

// --- interface --------------------------------------------------------------o

void mad_trk_srad_damp_t (mflw_t *m, int i, num_t aelw, num_t el, num_t e,
                          num_t es, num_t eh, num_t bsol, num_t crad, num_t out[])
{
  assert(m && tolower(m->tflw.knd) == 't' && out);
  assert(0 <= i && i < m->tflw.npar);
  srad_damp<map_t>(m->tflw, i, aelw, el, e, es, eh, bsol, crad, out);
}

void mad_trk_srad_damp_p (mflw_t *m, int i, num_t aelw, num_t el, num_t e,
                          num_t es, num_t eh, num_t bsol, num_t crad, num_t out[])
{
  assert(m && tolower(m->pflw.knd) == 'p' && out);
  assert(0 <= i && i < m->pflw.npar);
  srad_damp<prm_t>(m->pflw, i, aelw, el, e, es, eh, bsol, crad, out);
}

// --- end --------------------------------------------------------------------o
