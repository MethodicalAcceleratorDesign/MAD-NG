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
  - Integrate the quantum excitation in the modal frame for twiss.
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
#include "mad_mat.h"
#include "mad_cst.h"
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

// end correction of the damping (R27), same operations as srad_dcor and bxby_d, bxbyh_d in
// madl_synrad.mad: dz = w [f,k], w = +-l^2/12, [f,k] = Dk f - Df k (f the field of the body,
// k the damping field per unit s); field and gradient per integrated strengths

template <typename M, typename T=M::T, typename V, typename R=M::R>
inline void bxby_d (const cflw<M> &m, const V &x, const V &y,
                    T &bx, T &by, T &bxx, T &byx, T &bxy, T &byy)
{
  T t(bx);
  bx  = R(m.ksl[m.nmul-1]), by  = R(m.knl[m.nmul-1]);
  bxx = 0., byx = 0.; // F' = gy + i gx: gx = dbx/dx, gy = dby/dx
  RFOR(i,m.nmul-1) {
    t   = byx*x - bxx*y + by;
    bxx = byx*y + bxx*x + bx;
    byx = t;
    t   = by*x - bx*y + R(m.knl[i]);
    bx  = by*y + bx*x + R(m.ksl[i]);
    by  = t;
  }
  bxy = byx, byy = -bxx;
}

template <typename M, typename T=M::T, typename V, typename R=M::R>
inline void bxbyh_d (const cflw<M> &m, const V &x, const V &y,
                     T &bx, T &by, T &bxx, T &byx, T &bxy, T &byy)
{
  T btx(bx), bty(bx), btxy(bx), btyy(bx), cx(bx), cy(bx);
  int k = -1;
  bx = 0., by = 0., bxx = 0., byx = 0., bxy = 0., byy = 0.;
  RFOR(i,m.snm) {
    btx = 0., bty = 0., btxy = 0., btyy = 0.;
    RFOR(j,m.snm-i-1) { ++k;
      cx   = btx + R(m.bfx[k]), cy   = bty + R(m.bfy[k]);
      btxy = btxy*y + cx      , btyy = btyy*y + cy;
      btx  = cx*y             , bty  = cy*y;
    }
    ++k;
    cx  = bx + btx + R(m.bfx[k]), cy  = by + bty + R(m.bfy[k]);
    bxx = bxx*x + cx            , byx = byx*x + cy;
    bxy = (bxy + btxy)*x        , byy = (byy + btyy)*x;
    bx  = cx*x                  , by  = cy*x;
  }
  btx = 0., bty = 0., btxy = 0., btyy = 0.;
  RFOR(i,m.snm) { ++k;
    cx   = btx + R(m.bfx[k]), cy   = bty + R(m.bfy[k]);
    btxy = btxy*y + cx      , btyy = btyy*y + cy;
    btx  = cx*y             , bty  = cy*y;
  }
  bx  += btx + R(m.bfx[k+1]), by  += bty + R(m.bfy[k+1]);
  bxy += btxy               , byy += btyy;
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R, typename V>
MAD_NOFMA // solenoid, kinetic momenta (see srad_dcors in madl_synrad.mad)
inline void srad_dcors (const cflw<M> &m, num_t crad, num_t eg, const V &x, const V &y,
                        const V &px, const V &py, const V &pt, const T &bx, const T &by,
                        const P &bz, const P &sc, const T &bxx, const T &byx, const T &bxy,
                        const T &byy, const P &w, T &dpx, T &dpy, T &dt, T &dpt)
{
  const num_t bet0 = m.beta;
  const int   edir = m.edir, chg = m.charge, qe = edir*chg;
  T qx (px + sc*y);
  T qy (py - sc*x);
  T d2 (1 + (2/bet0)*pt + sqr(pt));
  T pz (sqrt(d2 - sqr(qx) - sqr(qy)));
  T _pz(1/pz);
  T u  (_pz*(_pz*_pz));
  T a  ((crad*(bet0*bet0))*(1 + bet0*pt)*(chg*chg));
  T bn (bx*qx + by*qy + bz*pz);
  T g  (d2*(sqr(bx) + sqr(by) + sqr(bz)) - sqr(bn));
  T fx ((2*sc)*(qy*_pz) - qe*by); // q' along the body
  T fy (qe*bx - (2*sc)*(qx*_pz));
  T bzp(bz*_pz);
  T Rk (a*g*_pz);
  T rf (a*((g*qx*u - 2*bn*(bx - bzp*qx)*_pz)*fx + (g*qy*u - 2*bn*(by - bzp*qy)*_pz)*fy));
  if (m.nmul > 1 || m.snm > 0) { // gradient
    T gx(2*d2*(bx*bxx + by*byx) - 2*bn*(bxx*qx + byx*qy));
    T gy(2*d2*(bx*bxy + by*byy) - 2*bn*(bxy*qx + byy*qy));
    rf += a*(gx*qx + gy*qy)*(_pz*_pz);
  }
  T wc (w*((1/bet0 + pt)/d2));
  dpx = -wc*(qx*rf + Rk*fx);
  dpy = -wc*(qy*rf + Rk*fy);
  dt  = (w*eg)*(Rk*_pz)/d2;
  dpt = -w*rf;
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R, typename V>
MAD_NOFMA // dx = dy = 0, dt from the velocity only (see srad_dcor in madl_synrad.mad)
inline void srad_dcor (const cflw<M> &m, num_t crad, num_t eg, const V &x, const V &y,
                       const V &px, const V &py, const V &pt, const T &bx, const T &by,
                       const P &bz, const P &sc, const T &bxx, const T &byx, const T &bxy,
                       const T &byy, const P &w, T &dpx, T &dpy, T &dt, T &dpt)
{
  if (fchk(sc, 0.0)) {
    srad_dcors(m, crad, eg, x, y, px, py, pt, bx, by, bz, sc, bxx, byx, bxy, byy, w,
               dpx, dpy, dt, dpt);
    return;
  }
  const num_t bet0 = m.beta;
  const int   edir = m.edir, chg = m.charge;
  P h(R(m.eh)*edir);
  T r  (1 + h*x);
  T d2 (1 + (2/bet0)*pt + sqr(pt));
  T pz (sqrt(d2 - sqr(px) - sqr(py)));
  T _pz(1/pz);
  T rp (r*_pz);
  T u  (rp*(_pz*_pz));
  T a  ((crad*(bet0*bet0))*(1 + bet0*pt)*(chg*chg));
  T bn (bx*px + by*py);
  T g  (d2*(sqr(bx) + sqr(by)) - sqr(bn));
  T qb (r*(edir*chg));
  T Rk (a*g*rp);
  T rf (bx);
  if (m.nmul > 1 || m.snm > 0) { // else uniform field (dipole): no gradient
    T gx(2*d2*(bx*bxx + by*byx) - 2*bn*(bxx*px + byx*py));
    T gy(2*d2*(bx*bxy + by*byy) - 2*bn*(bxy*px + byy*py));
    rf = a*((gx*rp + g*h*_pz)*(rp*px) + (g*px*u - 2*bn*bx*rp)*(h*pz - qb*by) +
            (gy*rp)*(rp*py) + (g*py*u - 2*bn*by*rp)*(qb*bx));
  } else
    rf = a*((g*h*_pz)*(rp*px) + (g*px*u - 2*bn*bx*rp)*(h*pz - qb*by) +
            (g*py*u - 2*bn*by*rp)*(qb*bx));
  T wc (w*((1/bet0 + pt)/d2));
  dpx = -wc*(px*rf - Rk*qb*by);
  dpy = -wc*(py*rf + Rk*qb*bx);
  dt  = (w*eg)*(Rk*rp)/d2;
  dpt = -w*rf;
}

// end correction at an end of the body: field and gradient at x, y (unchanged by the
// correction), dz added after the forward kick or removed before the backward one by fixed
// point (exact inverse); its temporaries only for the two corrected kicks of the body

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
MAD_NOFMA
inline void srad_dcorr (cflw<M> &m, M &p, const P &el, const P &aelw, int sd,
                        const P &bz, const P &sc)
{
  T bx(p.x), by(p.x), bxx(p.x), byx(p.x), bxy(p.x), byy(p.x);
  if      (m.snm  > 0) bxbyh_d(m, p.x, p.y, bx, by, bxx, byx, bxy, byy);
  else if (m.nmul > 0) bxby_d (m, p.x, p.y, bx, by, bxx, byx, bxy, byy);
  else                 bx = 0., by = 0., bxx = 0., byx = 0., bxy = 0., byy = 0.; // solenoid
  bx /= el, by /= el, bxx /= el, byx /= el, bxy /= el, byy /= el;

  T dpx(p.x), dpy(p.x), dt(p.x), dpt(p.x);
  P w(aelw); w = sd*(aelw*aelw)/3;
  const num_t eg = 1/sqr(m.betgam);

  if (m.sdir > 0) {
    srad_dcor(m, m.crad, eg, p.x, p.y, p.px, p.py, p.pt, bx, by, bz, sc, bxx, byx, bxy, byy, w,
              dpx, dpy, dt, dpt);
    p.t += dt, p.px += dpx, p.py += dpy, p.pt += dpt;
    return;
  }

  T px0(p.x), py0(p.x), t0(p.x), pt0(p.x);
  px0 = p.px, py0 = p.py, t0 = p.t, pt0 = p.pt;
  const int nmax = std::max(10, (int)p.pt.mo()+1);
  bool more = true;
  for (int n=0; more && n < nmax; ++n) {
    srad_dcor(m, m.crad, eg, p.x, p.y, p.px, p.py, p.pt, bx, by, bz, sc, bxx, byx, bxy, byy, w,
              dpx, dpy, dt, dpt);
    dpx = px0-dpx, dpy = py0-dpy, dpt = pt0-dpt;
    more = !(mad_tpsa_equ(dpx.ptr(), p.px.ptr(), 1e-17) &&
             mad_tpsa_equ(dpy.ptr(), p.py.ptr(), 1e-17) &&
             mad_tpsa_equ(dpt.ptr(), p.pt.ptr(), 1e-17));
    p.px = dpx, p.py = dpy, p.t = t0-dt, p.pt = dpt;
  }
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
inline void srad_damp (cflw<M> &m, num_t lw, int is, int sd, num_t *snapshot = nullptr)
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
    bool cor = ((is == 0 && sd > 0) || (is == m.nsl && sd < 0)) &&    // end correction (ends
               (m.snm > 0 || m.nmul > 0 || fchk(bsol, 0.0));      // of a body, sd = 0: thin;
                                       // inner boundaries: opposite weights, net O(R^2))

    if      (m.snm  > 0) bxbyh(m, p.x, p.y, bx, by);
    else if (m.nmul > 0) bxby (m, p.x, p.y, bx, by);
    else                 bx = 0., by = 0.;

    if (bx.isnul() && by.isnul() && !fchk(bsol, 0.0)) {
      out[mad_srad_dp1] = out[mad_srad_ndp1] =
        std::sqrt(1 + (2/m.beta)*p.pt[0] + p.pt[0]*p.pt[0]);
      out[mad_srad_h2 ] = 0;
      continue;
    }

    if (snapshot) {
      num_t *a = snapshot + i*mad_srad_nsnapshot;
      for (int j=0; j<6; ++j) mad_tpsa_getv(m.par[i][j], 1, 6, a+6*j);
      a[mad_srad_x0 ] = p.x [0];
      a[mad_srad_pt0] = p.pt[0];
    }

    bx /= el, by /= el;

    num_t dpz = 0;
    if (cor && m.sdir < 0) { // correction removed before the backward kick, at the input point
      dpz = std::sqrt(1 + (2/m.beta)*p.pt[0] + p.pt[0]*p.pt[0]); // input (tapering, emittances)
      srad_dcorr(m, p, el, aelw, sd, bz, sc);
    }

    T dp1(p.x), rfac(p.x);
    bool kck = srad_rfac(m, bx, by, bz, sc, p.x, p.y, p.px, p.py, p.pt,
                         aelw, e, es, eh, m.crad, dp1, rfac, out);
    if (dpz > 0) out[mad_srad_dp1] = dpz; // backward correction: input point
    if (!kck) {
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

      if (cor) { // correction after the forward kick, at the output point
        srad_dcorr(m, p, el, aelw, sd, bz, sc);
        out[mad_srad_ndp1] = std::sqrt(1 + (2/m.beta)*p.pt[0] + p.pt[0]*p.pt[0]); // tapering
      }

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

void mad_trk_srad_damp_t (mflw_t *m, num_t lw, int is, int sd)
{
  assert(m && tolower(m->tflw.knd) == 't');
  srad_damp<map_t>(m->tflw, lw, is, sd);
}

void mad_trk_srad_damp_p (mflw_t *m, num_t lw, int is, int sd)
{
  assert(m && tolower(m->pflw.knd) == 'p');
  srad_damp<prm_t>(m->pflw, lw, is, sd);
}

void mad_trk_srad_snapshot_t (mflw_t *m, num_t lw, int is, int sd, num_t a[])
{
  assert(m && tolower(m->tflw.knd) == 't');
  srad_damp<map_t>(m->tflw, lw, is, sd, a);
}

void mad_trk_srad_snapshot_p (mflw_t *m, num_t lw, int is, int sd, num_t a[])
{
  assert(m && tolower(m->pflw.knd) == 'p');
  srad_damp<prm_t>(m->pflw, lw, is, sd, a);
}

// The weak-focusing formula uses G applied to d three times and accumulates
// the quartic Euler-Maclaurin correction in the modal frame.
MAD_NOFMA
static void emit_weak (const num_t a[], num_t h, num_t hs, num_t ez,
                       num_t px, num_t py, num_t pz, num_t dx, num_t dy,
                       num_t var, num_t hlw, num_t sl, num_t out[])
{
  num_t b[6][4] = {{0}, {dx}, {0}, {dy}, {0}, {1}};
  num_t w[6][4];
  const num_t q = 1/(pz*pz*pz), d = h/pz;
  for (int j=0; j<3; ++j) {
    const num_t x=b[0][j], u=b[1][j], v=b[3][j], e=b[5][j];
    b[0][j+1] = d*px*x + hs*q*((pz*pz+px*px)*u + px*py*v - px*ez*e);
    b[1][j+1] = -h*h*x - d*(px*u + py*v - ez*e);
    b[2][j+1] = d*py*x + hs*q*(px*py*u + (pz*pz+py*py)*v - py*ez*e);
    b[4][j+1] = -d*ez*x - hs*q*(ez*px*u + ez*py*v + (pz*pz-ez*ez)*e);
  }
  mad_mat_solve(a, &b[0][0], &w[0][0], 6, 6, 4, mad_cst_EPS);
  const num_t cf = sl*var/hlw, cf3 = (sl < 0 ? -sl*sl : sl*sl)/5*var/hlw;
  for (int k=0; k<3; ++k) {
    const num_t *u=w[2*k], *v=w[2*k+1];
    out[k] = out[k] + 0.5*var*(u[0]*u[0] + v[0]*v[0]) - cf*(u[0]*u[1] + v[0]*v[1])
           + cf3*(3*(u[1]*u[2] + v[1]*v[2]) + u[0]*u[3] + v[0]*v[3]);
  }
}

// Nodes and weights of Gauss-Legendre on [0,1] (exact for degrees <= 15).
static constexpr num_t emit_nodes[] = {
  0.019855071751231884, 0.10166676129318663, 0.23723379504183551, 0.40828267875217510,
  0.59171732124782490, 0.76276620495816449, 0.89833323870681337, 0.98014492824876812
};
static constexpr num_t emit_weights[] = {
  0.050614268145188130, 0.11119051722668724, 0.15685332293894364, 0.18134189168918100,
  0.18134189168918100, 0.15685332293894364, 0.11119051722668724, 0.050614268145188130
};

// Covariance of rank-one recoil. Integrate the squared degree-7 polynomial
// of exp(z H)d in the modal frame. Bound the even and odd Taylor tails by
// the first omitted terms and the infinity norm of |H|^2. If the bound is
// too large (or if the modal matrix is singular), keep the Van Loan path.
static bool emit_poly (const num_t a[], num_t h, num_t hs, num_t ez,
                       num_t px, num_t py, num_t pz, num_t dx, num_t dy,
                       num_t kq, num_t step, num_t var, num_t out[])
{
  if (!std::isfinite(dx) || !std::isfinite(dy)) return false;
  const num_t q = hs/(pz*pz*pz), d = h/pz;
  const num_t H[6][6] = {
    {step*d*px, step*q*(pz*pz+px*px), 0, step*q*px*py, 0, -step*q*px*ez},
    {-step*(h*h+kq), -step*d*px, 0, -step*d*py, 0, step*d*ez},
    {step*d*py, step*q*px*py, 0, step*q*(pz*pz+py*py), 0, -step*q*py*ez},
    {0, 0, step*kq, 0, 0, 0},
    {-step*d*ez, -step*q*ez*px, 0, -step*q*ez*py, 0, -step*q*(pz*pz-ez*ez)},
    {0, 0, 0, 0, 0, 0}
  };

  num_t coeff[6][8] = {{0}, {dx}, {0}, {dy}, {0}, {1}};
  num_t norm[6] = {}, rho = 0;
  for (int i=0; i<6; ++i)
    for (int j=0; j<6; ++j) norm[i] += std::abs(H[i][j]);
  for (int i=0; i<6; ++i) {
    num_t row=0;
    for (int j=0; j<6; ++j) row += std::abs(H[i][j])*norm[j];
    if (!(row < 1)) return false;
    rho = std::max(rho, row);
  }
  rho *= 1+16*mad_cst_EPS;
  if (!(rho < 1)) return false;

  for (int n=1; n<8; ++n)
    for (int i=0; i<6; ++i) {
      num_t s=0;
      for (int j=0; j<6; ++j) s += H[i][j]*coeff[j][n-1];
      coeff[i][n] = s/n;
    }

  // b8 = H^2 b6 / (7*8), b9 = H^2 b7 / (8*9). Each later term
  // in either subsequence has a norm ratio bounded by rho/(9*10).
  // Allow two eps of absolute truncation in the recoil vector (d[5] = 1).
  num_t even=0, odd=0;
  for (int i=0; i<6; ++i) {
    even = std::max(even, std::abs(coeff[i][6]));
    odd  = std::max(odd , std::abs(coeff[i][7]));
  }
  if (!(rho*(even/56 + odd/72) <= 2*mad_cst_EPS*(1-rho/90))) return false;

  num_t w[6][8];
  if (mad_mat_solve(a, &coeff[0][0], &w[0][0], 6, 6, 8, mad_cst_EPS) != 6)
    return false;
  for (int k=0; k<3; ++k) {
    const num_t *u=w[2*k], *v=w[2*k+1];
    num_t integral=0;
    for (int n=0; n<8; ++n) {
      num_t x=u[7], y=v[7], z=emit_nodes[n];
      for (int j=6; j>=0; --j) {
        x = x*z+u[j];
        y = y*z+v[j];
      }
      integral += emit_weights[n]*(x*x+y*y);
    }
    out[k] += 0.5*var*integral;
  }
  return true;
}

log_t mad_srad_emit (const num_t a[], num_t h, num_t hs, num_t ez,
                    num_t px, num_t py, num_t pz, num_t dx, num_t dy,
                    num_t kq, num_t var, num_t hlw, num_t sl, num_t out[])
{
  const num_t len = std::sqrt(3*std::abs(sl));
  if ((h*h + std::abs(kq))*(4*len*len) < 12e-6) {
    emit_weak(a, h, hs, ez, px, py, pz, dx, dy, var, hlw, sl, out);
    return true;
  }
  return emit_poly(a, h, hs, ez, px, py, pz, dx, dy, kq, sl<0 ? len : -len, var, out);
}

// --- end --------------------------------------------------------------------o
