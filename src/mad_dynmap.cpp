/*
 o-----------------------------------------------------------------------------o
 |
 | Dynamic maps implementation in mixed C/C++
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

// control mdump code (+2.5% code size), (basic) speed and C++ tests
#define TPSA_DBGMDUMP 1
#define TPSA_SPDTESTS 0
#define TPSA_CPPTESTS 0

// --- includes ---------------------------------------------------------------o

#include <optional>

#include "mad_dynmap.hpp"
#include "mad_tmat.hpp"

extern "C" {
#include "mad_log.h"
#include "mad_cst.h"
#include "mad_mem.h"
#include "mad_mat.h"
}

// --- types (see mad_dynmap.hpp) ---------------------------------------------o

extern "C" {
const size_t mad_cflw_rsize = sizeof(struct cflw<par_t>);
const size_t mad_cflw_tsize = sizeof(struct cflw<map_t>);
const size_t mad_cflw_psize = sizeof(struct cflw<prm_t>);
const size_t mad_cflw_xsize = sizeof(union  cflw_x     );
} // extern "C"

// --- implementation ---------------------------------------------------------o

using namespace mad;

// --- debug ------------------------------------------------------------------o

#if TPSA_DBGMDUMP // set to 0 to remove debug code, ~2.5% of code size
#define mdump(n) if (m.dbg) mdump<M>(m, __func__, n)
#else
#define mdump(n)
#endif

#define tdump(t) if (m.dbg) tdump<M>(m, t, MKSTR(t), __func__, __LINE__)

template <typename M, typename T=M::T>
inline void (mdump) (cflw<M> &m, str_t s, int n)
{
  if (!m.dbg) return; // dbg = debug-3

  char fun[50];
  snprintf(fun, 50, "%s:%d", s, n);
  printf("@@ %-15s %-15s ", m.name, fun);

  if (!m.npar) { printf("no particle found\n"); return; }

  M p(m,0);
  if constexpr (std::is_floating_point<T>::value)
    printf("% -.16e  % -.16e  % -.16e  % -.16e  % -.16e  % -.16e",
                p.x,    p.px,     p.y,    p.py,     p.t,    p.pt);
  else if (m.dbg == 1)
    printf("% -.16e  % -.16e  % -.16e  % -.16e  % -.16e  % -.16e",
             p.x[0], p.px[0],  p.y[0], p.py[0],  p.t[0], p.pt[0]);
  else if (m.dbg == 2) {
    printf("% -.16e  % -.16e  % -.16e  % -.16e  % -.16e  % -.16e  ",
             p.x[0], p.px[0],  p.y[0], p.py[0],  p.t[0], p.pt[0]);
    FOR(i,1,7) { printf("% -.16e  ", p. x[i]); }
    FOR(i,1,7) { printf("% -.16e  ", p.px[i]); }
    FOR(i,1,7) { printf("% -.16e  ", p. y[i]); }
    FOR(i,1,7) { printf("% -.16e  ", p.py[i]); }
    FOR(i,1,7) { printf("% -.16e  ", p. t[i]); }
    FOR(i,1,6) { printf("% -.16e  ", p.pt[i]); } printf("% -.16e ", p.pt[6]);
  }
  else if (n) { // only on exit
    printf("\n");
    stdout << p.x .set("X" )
           << p.px.set("PX")
           << p.y .set("Y" )
           << p.py.set("PY")
           << p.t .set("T" )
           << p.pt.set("PT");
  }
  printf("\n");
}

template <typename M, typename T=M::T>
inline void (tdump) (cflw<M> &m, T &t, str_t s, str_t f, int n)
{
  if (!m.dbg) return;

  char fun[50];
  snprintf(fun, 50, "%s:%d:%s", f, n, s);
  printf("@@ %-15s %-25s ", m.name, fun);

  if constexpr (std::is_floating_point<T>::value)
    printf("% -.16e\n", t);
  else {
    printf(" [%p->%p->%p]\n", (void*)&t, (void*)t.ptr(), *(void**)t.ptr());
    stdout << t;
    printf("\n");
  }
}

// --- constants --------------------------------------------------------------o

const num_t minlen = mad_cst_MINLEN;
const num_t minang = mad_cst_MINANG;
const num_t minstr = mad_cst_MINSTR;

const num_t    pi_clight = mad_cst_PI /mad_cst_CLIGHT;
const num_t twopi_clight = mad_cst_2PI/mad_cst_CLIGHT;

// --- patches ----------------------------------------------------------------o

// rotation of the angle a (no threshold, a may be a number, a tpsa or a ref)
template <typename M, typename T=M::T, typename P=M::P, typename V>
inline void xrotation (cflw<M> &m, const V &a)
{
  mdump(0);
  P sa=sin(a), ca=cos(a), ta=tan(a);

  FOR(i,m.npar) {
    M p(m,i);
    T   pz = sqrt(1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.px) - sqr(p.py));
    T _ptt = p.y/(1 - ta*p.py/pz);
    T _pzt = ta*_ptt/pz;

    // eq. 127 in Forest06
    p.y   = _ptt/ca;
    p.py  = ca*p.py + sa*pz;
    p.x  += _pzt*p.px;
    p.t  -= _pzt*(1/m.beta+p.pt);
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename V>
inline void yrotation (cflw<M> &m, const V &a)
{
  mdump(0);
  P sa=sin(a), ca=cos(a), ta=tan(a);

  FOR(i,m.npar) {
    M p(m,i);
    T   pz = sqrt(1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.px) - sqr(p.py));
    T _ptt = p.x/(1 - ta*p.px/pz);
    T _pzt = ta*_ptt/pz;

    // eq. 127 in Forest06
    p.x   = _ptt/ca;
    p.px  = ca*p.px + sa*pz;
    p.y  += _pzt*p.py;
    p.t  -= _pzt*(1/m.beta+p.pt);
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename V>
inline void srotation (cflw<M> &m, const V &a)
{
  mdump(0);
  P sa=sin(a), ca=cos(a);

  FOR(i,m.npar) {
    M p(m,i);
    T nx  = ca*p.x  + sa*p.y;
    T npx = ca*p.px + sa*p.py;

    p.y  = ca*p.y  - sa*p.x;
    p.py = ca*p.py - sa*p.px;
    p.x  = nx;
    p.px = npx;
  }
  mdump(1);
}

// rotation of the element angle or of the angle given, weighted by lw and edir
template <typename M, typename P=M::P, typename R=M::R, typename V>
inline void xrotation (cflw<M> &m, num_t lw, const V &dphi_)
{
  if (!(fchk(dphi_, minang) || fchk(m.ang, minang))) return;
  P a(R(m.ang));
  if (fchk(dphi_, minang)) a = lw*m.edir*dphi_; else a = lw*m.edir*R(m.ang);
  xrotation<M>(m, a);
}

template <typename M, typename P=M::P, typename R=M::R, typename V>
inline void yrotation (cflw<M> &m, num_t lw, const V &dthe_)
{
  if (!(fchk(dthe_, minang) || fchk(m.ang, minang))) return;
  P a(R(m.ang));
  if (fchk(dthe_, minang)) a = -lw*m.edir*dthe_; else a = -lw*m.edir*R(m.ang);
  yrotation<M>(m, a);
}

template <typename M, typename P=M::P, typename R=M::R, typename V>
inline void srotation (cflw<M> &m, num_t lw, const V &dpsi_)
{
  if (!(fchk(dpsi_, minang) || fchk(m.ang, minang))) return;
  P a(R(m.ang));
  if (fchk(dpsi_, minang)) a = lw*dpsi_; else a = lw*R(m.ang); // x-y rotation: no edir
  srotation<M>(m, a);
}

// translation (drift without time of flight correction if dz is not null)
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R,
          typename X, typename Y, typename Z>
inline void translate (cflw<M> &m, num_t lw, const X &dx_, const Y &dy_, const Z &dz_)
{
  if (!(fchk(dx_, 0.0) || fchk(dy_, 0.0) || fchk(dz_, 0.0))) return;
  mdump(0);
  P dx(R(m.dx)), dy(R(m.dy)), dz(R(m.ds));
  dx = lw*dx_; // transverse offsets: no edir
  dy = lw*dy_;
  dz = lw       *dz_;

  if (!fchk(dz, 0.0))
    FOR(i,m.npar) {
      M p(m,i);
      p.x -= dx;
      p.y -= dy;
    }
  else
    FOR(i,m.npar) {
      M p(m,i);
      T l_pz = dz*invsqrt(1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.px) - sqr(p.py));

      p.x = p.x + l_pz*p.px - dx; // same order as the Lua map
      p.y = p.y + l_pz*p.py - dy;
      p.t -= l_pz*(1/m.beta+p.pt);
    }
  mdump(1);
}

template <typename M, typename R=M::R>
inline void translate (cflw<M> &m, num_t lw)
{
  translate<M>(m, lw, R(m.dx), R(m.dy), R(m.ds));
}

// standard rotations of the particles, x' = R(a)*x for Rx, Ry, Rz
template <typename M, typename P=M::P, typename R=M::R, typename V>
inline void rot_x (cflw<M> &m, const V &a_)
{ if (fchk(a_, 0.0)) { P a(R(m.ang)); a = -a_; xrotation<M>(m, a); } }

template <typename M, typename P=M::P, typename R=M::R, typename V>
inline void rot_y (cflw<M> &m, const V &a_)
{ if (fchk(a_, 0.0)) { P a(R(m.ang)); a =  a_; yrotation<M>(m, a); } }

template <typename M, typename P=M::P, typename R=M::R, typename V>
inline void rot_z (cflw<M> &m, const V &a_)
{ if (fchk(a_, 0.0)) { P a(R(m.ang)); a = -a_; srotation<M>(m, a); } }

// particle-side of survey's changeref (V = V+W*T, W = W*Rf)
// sdir>0: x' = Rf^t*(x-T)  ; sdir<0: x' = Rf^t*x+T, Rf = rotzxy(-e*dphi, e*dthe, dpsi), e = edir for a patch, 1 for a misalignment
template <typename M, typename R=M::R>
inline void rotrf (cflw<M> &m, bool inv)
{
  if (inv) { rot_y<M>(m, -(m.edir*R(m.dthe))); rot_x<M>(m,  m.edir*R(m.dphi)); rot_z<M>(m, -R(m.dpsi)); }
  else     { rot_z<M>(m,  R(m.dpsi)); rot_x<M>(m, -(m.edir*R(m.dphi))); rot_y<M>(m,  m.edir*R(m.dthe)); }
}

template <typename M, typename R=M::R>
inline void changeref (cflw<M> &m, bool trn, bool rot)
{
  bool inv = m.sdir > 0;

  if (m.sdir > 0) {
    if (trn) translate<M>(m, m.sdir);
    if (rot) rotrf<M>(m, inv);
  } else {
    if (rot) rotrf<M>(m, inv);
    if (trn) translate<M>(m, m.sdir);
  }
}

template <typename M, typename R=M::R>
inline void changeref (cflw<M> &m, num_t lw)
{
  bool trn = fchk(m.dx  , minlen) || fchk(m.dy  , minlen) || fchk(m.ds  , minlen);
  bool rot = fchk(m.dthe, minang) || fchk(m.dphi, minang) || fchk(m.dpsi, minang);

  if (!trn && !rot) return;
  mdump(0);
  changeref<M>(m, trn, rot); (void)lw;
  mdump(1);
}

// --- misalignments ----------------------------------------------------------o

// x' = M*x for M = Ry(ay)*Rx(ax)*Rz(az) (or its transpose), same angles as survey
template <typename M, typename P=M::P> MAD_NOFMA
inline void rotateg (cflw<M> &m, const mat3<P> &W, bool inv)
{
  const P &w3 = W.a[inv ? 6 : 2], &w4 = W.a[inv ? 1 : 3], &w5 = W.a[4],
          &w6 = W.a[inv ? 7 : 5], &w9 = W.a[8];

  P ax = -atan2( w6, sqrt(sqr(w4)+sqr(w5)));
  P ay = -atan2(-w3, w9);
  P az = -atan2(-w4, w5);

  rot_z<M>(m, az);
  rot_x<M>(m, ax);
  rot_y<M>(m, ay);
}

template <typename M>
inline void misalignent (cflw<M> &m)
{
  mdump(0);
  const int edir = m.edir;
  m.edir = 1; // a misalignment is not sensitive to edir
  changeref<M>(m, m.trn, m.rot);
  m.edir = edir;
  mdump(1);
}

// Rb = We^t*R*We, Tb = We^t*(R*Ve+T-Ve), (Ve,We) = exit of the element in its frame
// sdir>0: x' = Rb*x+Tb  ; sdir<0: x' = Rb^t*(x-Tb)
template <typename M, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void misalignexi (cflw<M> &m)
{
  mdump(0);
  const int edir = m.edir;
  P pr(R(m.dx)); // prototype of the shape
  vec3<P> Ve(pr), T(pr), V(pr), Tb(pr);
  mat3<P> We(pr), Rm(pr), A(pr), Rb(pr);

  // (Ve,We): body frame given (assembly with its sref, element with sub-elements changing its body: tilt
  // included) or chord and angle of the element
  if (m.asmb) {
    FOR(i,3) Ve.a[i] = m.Va[i];
    FOR(i,9) We.a[i] = m.Wa[i];
  } else {
    P el(pr), emang(pr);
    el = R(m.el);
    if (fchk(R(m.eld), 0.0)) el = R(m.eld);
    if (fval(el) < 0) el = -el;
    emang = edir*R(m.mang);

    Ve.a[1] = 0.0;
    if (!fchk(emang, minang)) {
      Ve.a[0] = 0.0;
      Ve.a[2] = el;
    } else {
      P h = 0.5*emang, sh = sinc(h);
      Ve.a[0] = -el*h*(sh*sh);
      Ve.a[2] =  el*sinc(emang);
    }
    emang = -emang;
    mat_roty(We, emang);
  }

  // tilt: conjugation by Rz(tilt), included in a body frame given
  P t(pr);
  t = R(m.tlt); // x-y roll: no edir
  if (!m.asmb && fchk(t, minang)) {
    mat3<P> Rt(pr);
    mat_rotz (Rt, t);
    mat_mulv (V , Rt, Ve);
    FOR(i,3) Ve.a[i] = V.a[i];
    mat_mul  (A , Rt, We);
    mat_mult (We, A , Rt);
  }

  // R = Ry(dthe)*Rx(-dphi)*Rz(dpsi), T = (dx,dy,dz) (not sensitive to edir)
  if (m.rot) {
    P ax(pr), ay(pr), az(pr);
    ax = -R(m.dphi); ay = R(m.dthe); az = R(m.dpsi);
    mat_rotzxy(Rm, ax, ay, az, false);
  } else
    mat_eye(Rm);

  if (m.trn) {
    T.a[0] = R(m.dx);
    T.a[1] = R(m.dy);
    T.a[2] = R(m.ds);
  } else
    vec_set(T, 0, 0, 0);

  mat_mul  (A , Rm, We);
  mat_tmul (Rb, We, A );
  mat_mulv (V , Rm, Ve);
  vec_add  (V , V , T );
  vec_sub  (V , V , Ve);
  mat_tmulv(Tb, We, V );

  if (m.sdir > 0) {
    rotateg<M>(m, Rb, false);
    translate<M>(m, -m.sdir, Tb.a[0], Tb.a[1], Tb.a[2]);
  } else {
    translate<M>(m, -m.sdir, Tb.a[0], Tb.a[1], Tb.a[2]);
    rotateg<M>(m, Rb, true);
  }
  mdump(1);
}

template <typename M>
inline void misalign (cflw<M> &m, num_t lw)
{
  if (lw >= 0) misalignent<M>(m);
  else         misalignexi<M>(m);
}

// --- special maps -----------------------------------------------------------o

template <typename M, typename T=M::T, typename P=M::P>
inline void drift_adj (cflw<M> &m, const P &l)
{
  if (!fchk(l, minlen)) return;

  mdump(0);
  FOR(i,m.npar) {
    M p(m,i);
    T l_pz = l*invsqrt(1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.px) - sqr(p.py));

    p.x += p.px*(l_pz-l);
    p.y += p.py*(l_pz-l);
    p.t  = p.t - (1/m.beta+p.pt)*l_pz + (1-m.T)/m.beta*l;
  }
  mdump(1);
}

// --- DKD maps ---------------------------------------------------------------o

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void strex_drift (cflw<M> &m, num_t lw, int is)
{                                            (void)is;
  P l = R(m.el)*lw;

  if (!fchk(l, minlen)) return;

  mdump(0);
  P ld = (fchk(m.eld, 0.0) ? R(m.eld) : R(m.el))*lw;

  FOR(i,m.npar) {
    M p(m,i);
    T l_pz = l*invsqrt(1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.px) - sqr(p.py));

    p.x += p.px*l_pz;
    p.y += p.py*l_pz;
    p.t  = p.t - (1/m.beta+p.pt)*l_pz + (1-m.T)/m.beta*ld;
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void strex_kick (cflw<M> &m, num_t lw, int is, bool no_k0l=false)
{                                           (void)is;
  if (!m.nmul || !m.charge) return;

  mdump(0);
  num_t wchg = lw*m.edir*m.charge;
  P dby(R(m.knl[0]));
  if (no_k0l) dby = R(m.knl[0]); else dby = 0.;

  FOR (i,m.npar) {
    M p(m,i);
    T bx(p.x), by(bx);
    bxby(m, p.x, p.y, bx, by);

    p.px -= wchg*(by-dby);
    p.py += wchg* bx;
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void strex_kicks (cflw<M> &m, num_t lw, M &p)
{
  num_t wchg = lw*m.edir*m.charge;
  P  hss = sqr(wchg)/lw*R(m.lrad)*sqr(R(m.ks)); // (charge*ks)^2
  T  _pz = invsqrt(1 + 2/m.beta*p.pt + sqr(p.pt)); // 1/(1+delta) as PTC KICKT: symplectic, reversible
  T  ang = (0.5*wchg)*R(m.lrad)*R(m.ks)*_pz;
  T  ca  = cos(ang), sa = sin(ang);

  T nx  = ca*p. x + sa*p. y;
  T npx = ca*p.px + sa*p.py;
  T ny  = ca*p. y - sa*p. x;
  T npy = ca*p.py - sa*p.px;
  T nt  = p.t - ang*(1/m.beta+p.pt)*(p.y*p.px - p.x*p.py)*sqr(_pz);

  p.x  = nx;
  p.px = npx - 0.25 *hss*nx*_pz;
  p.y  = ny;
  p.py = npy - 0.25 *hss*ny*_pz;
  p.t  = nt  - 0.125*hss*(1/m.beta+p.pt)*(sqr(nx)+sqr(ny))*pow(_pz,3);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void strex_kickhs (cflw<M> &m, num_t lw, int is)
{                                             (void)is;
  if (!m.charge || (!m.nmul && !fchk(m.ks, 0.))) {
    if (fchk(m.mang, minang)) yrotation<M>(m, lw, -R(m.mang));
    return;
  }

  mdump(0);
  num_t wchg = lw*m.edir*m.charge;

  bool rot = fchk(m.mang, minang); // angle: exact frame rotation as survey, split around the kick
  P a(0.5*lw*m.edir*R(m.mang)), sa=sin(a), ca=cos(a), ta=tan(a);

  auto yrot = [&](M &p) { // eq. 127 in Forest06
    T   pz = sqrt(1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.px) - sqr(p.py));
    T _ptt = p.x/(1 - ta*p.px/pz);
    T _pzt = ta*_ptt/pz;
    p.x   = _ptt/ca;
    p.px  = ca*p.px + sa*pz;
    p.y  += _pzt*p.py;
    p.t  -= _pzt*(1/m.beta+p.pt);
  };

  FOR(i,m.npar) {
    M p(m,i);

    if (rot) yrot(p);

    if (m.sdir == -1) strex_kicks(m, lw, p);

    // multipole: field kick (fpp_book KICKTR)
    if (m.nmul > 0) {
      T bx(p.x), by(bx);
      bxby(m, p.x, p.y, bx, by);

      p.px -= wchg*by;
      p.py += wchg*bx;

      // field curvature: thin limit of the sector bend, px' = h pz - q k0 (1 + h x), the field over the
      // curved frame focuses by q k0 h x: q knl[1] angle/lrad (edir flips both the field and the curvature)
      if (rot && fchk(m.lrad, minlen))
        p.px -= (wchg*m.edir)*(R(m.knl[0])*R(m.mang)/R(m.lrad))*p.x;
    }

    if (m.sdir == 1) strex_kicks(m, lw, p);

    if (rot) yrot(p);
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void curex_drift (cflw<M> &m, num_t lw, int is)
{                                            (void)is;
  mdump(0);
  P ld  = R(m.el)*lw;
  P ang = R(m.eh)*R(m.el)*lw*m.edir, rho = 1/R(m.eh)*m.edir;
  P ca  = cos(ang), sa = sin(ang), sa2 = sin(ang/2);

  FOR(i,m.npar) {
    M p(m,i);
    T   pz = sqrt(1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.px) - sqr(p.py));
    T  pxt = p.px/pz;
    T _ptt = inv(ca - sa*pxt);
    T  pst = (p.x+rho)*sa*_ptt/pz;

    p.x  = (p.x + rho*(2*sqr(sa2) + sa*pxt))*_ptt;
    p.px = ca*p.px + sa*pz;
    p.y += pst*p.py;
    p.t  = p.t - pst*(1/m.beta+p.pt) + (1-m.T)/m.beta*ld;
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename R=M::R>
inline void curex_kick (cflw<M> &m, num_t lw, int is, bool no_k0l=false)
{                                           (void)is;
  if (!m.nmul || !m.charge) return;

  mdump(0);
  num_t wchg = lw*m.edir*m.charge;

  FOR(i,m.npar) {
    M p(m,i);
    T bx(p.x), by(bx);
    T r = 1+p.x*R(m.eh)*m.edir;

    if (m.snm) bxbyh(m, p.x, p.y, bx, by); else bx = 0., by = R(m.knl[0]);

    p.px -= wchg*by*r;
    p.py += wchg*bx*r;

    if (no_k0l) p.px += (wchg*R(m.knl[0]))*r;
  }
  mdump(1);
}

// --- TKT maps ---------------------------------------------------------------o

// --- sbend ---

// exact bodies of bends: the maps of Forest (SSEC, SPAR) divide by the dipole kick and lose digits
// as 2e-17/|k0 l|, the map of Sagan is regular: the latter below bend_kmin of bending angle per step
// (kick k0 l lw, or the angle of the reference for a sector body), as the Lua maps
const num_t bend_kmin  = 1e-3; // sector body (SSEC)
const num_t rbend_kmin = 1e-5; // straight body (SPAR)

// --- bend without singularity ---

// exact body of a bend, regular at zero field and at zero curvature (D. Sagan, Bmad, exact
// sector bend), written without the angles of the particle (see the Lua map bend_thick_ds: same
// operations in the same order, bit identical); 8 costly operations per particle
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void bend_thick_ds (cflw<M> &m, num_t lw, int is)
{                                              (void)is;
  mdump(0);
  P L     = R(m.el)*lw;
  P ld    = (fchk(m.eld, 0.0) ? R(m.eld) : R(m.el))*lw; // length of the reference (true rbend: arc)
  P g     = R(m.eh)*m.edir;
  P theta = g*L;
  P k0q   = R(m.knl[0])/R(m.el)*m.edir*m.charge;
  P th2   = sqr(theta);
  auto [sinc_th_, cos_th_] = sincosq (th2); // sinc(theta), cos(theta)
  auto [sncm_th_, cosm_th] = sincosmq(th2); // _, (cos(theta)-1)/theta^2
  P sinc_th = sinc_th_, cos_th = cos_th_;   (void)sncm_th_;
  P sin_th  = theta*sinc_th;
  P Lsc     = L*sinc_th;                    // chord of the reference
  P gLsc    = g*Lsc;
  P xc      = sqr(L)*g*cosm_th;             // shift of x by the curvature
  num_t sgn = lw < 0 ? -1 : 1;
  bool  xi1 = mad::fabs(k0q) <= minstr;       // first form of xi: second undefined at zero field

  FOR(i,m.npar) {
    M p(m,i);
    T pw2 = 1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.py);
    T pz  = sqrt(pw2 - sqr(p.px));
    T cpp = cos_th*pz - sin_th*p.px;        // pw cos(phi)
    T spp = sin_th*pz + cos_th*p.px;        // pw sin(phi)
    T ah  = Lsc + gLsc*p.x;                 // (1+g x) L sinc(theta)
    T alp = (2*spp - k0q*ah)*ah;            // pw alpha
    T rt  = sqrt(sqr(cpp) + k0q*alp);
    T xi  = xi1 || fval(cpp) > 0 ? alp/(rt + cpp) : (rt - cpp)/k0q;
    T A   = sgn*(Lsc + p.x*sin_th);         // -lcv
    T r2  = sqr(A) + sqr(xi);
    T _r  = invsqrt(r2);
    T thh = theta + atan2(p.px*A - sgn*pz*xi, pz*A + sgn*p.px*xi); // phi - sgn psi
    T q   = sgn*r2*_r*invsqrt(pw2)/sinc(thh);                    // path length / pw

    p.x  = p.x*cos_th + xc + xi;
    p.px = ((2*sgn)*xi*A*cpp - (sqr(A) - sqr(xi))*spp)*sqr(_r);
    p.y += p.py*q;
    p.t  = p.t - (1/m.beta+p.pt)*q + (1-m.T)/m.beta*ld;
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void sbend_thick (cflw<M> &m, num_t lw, int is)
{
  if (!fchk(R(m.knl[0]), minang)) return curex_drift<M>(m, lw, is); // no field (k0 l: angle)
  if (mad::fabs(R(m.knl[0]))*std::abs(lw*m.charge) < bend_kmin ||
      mad::fabs(R(m.eh))*mad::fabs(R(m.el))*std::abs(lw) < bend_kmin) return bend_thick_ds<M>(m, lw, is);

  mdump(0);
  P ld  = R(m.el)*lw;
  P ang = R(m.eh)*R(m.el)*lw*m.edir, rho=1/R(m.eh)*m.edir;
  P k0q = R(m.knl[0])/R(m.el)*(m.edir*m.charge);
  P ca  = cos(ang), sa = sin(ang), sa2 = sin(ang/2);

  FOR(i,m.npar) {
    M p(m,i);
    T  pw2 = 1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.py);
    T   pz = sqrt(pw2 - sqr(p.px));
    T   ks = k0q*(rho+p.x);
    T  pzx = pz - ks;
    T  npx = sa*pzx + ca*p.px;
    T  pzs = sqrt(pw2 - sqr(npx));

    T dnpx = npx - p.px;
    T  dpz = -dnpx*(npx + p.px)/(pzs + pz);
    T ddpx = -2*pzx*sqr(sa2) - p.px*sa;
    T   dx = (dpz - ddpx)/k0q;
    T   cu = pz*ca - p.px*sa;
    T   su = p.px*ca + pz*sa;
    T   da = cu*pzs + su*npx;
    // The rationalized sine is accurate for small fields; its common scale vanishes
    // near pi. Use the unscaled cross and dot products in the rear half-plane.
    T dxs = (fval(da) < 0 ? atan2(su*pzs-cu*npx, da)
                          : atan2(ks*sa*(da+pw2), da*(pzs+cu)))/k0q;

    // eq. 126 in Forest06
    p.x += dx;
    p.px = npx;
    p.y += dxs*p.py;
    p.t  = p.t - dxs*(1/m.beta+p.pt) + (1-m.T)/m.beta*ld;
  }
  mdump(1);
}

#if 0
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void sbend_thick_ds (cflw<M> &m, num_t lw, int is)
{                                               (void)is;
  if (!m.charge || !fchk(R(m.knl[0]), 0.0)) return curex_drift<M>(m, lw, is);

  mdump(0);
  P ld  = R(m.el)*lw;
  P ang = R(m.eh)*R(m.el)*lw*m.edir, rho=1/R(m.eh)*m.edir;
  P k0q = R(m.knl[0])/R(m.el)*(m.edir*m.charge);
  P ca  = cos(ang), sa = sin(ang), s2a = sin(2*ang);

  FOR(i,m.npar) {
    M p(m,i);
    T  pw2 = 1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.py);
    T   pz = sqrt(pw2 - sqr(p.px));
    T   xr = p.x+rho;
    T  pzx = pz - k0q*xr;
    T  npx = sa*pzx + ca*p.px;
    T  dpx = ca*pzx - sa*p.px;
    T _ptt = invsqrt(pw2);

    T  xt1 = -k0q*sqr(p.x) + 2*(pz*xr - (k0q*rho)*p.x) - k0q*sqr(rho);
    T   xi = p.px*_ptt;
    T zeta =  npx*_ptt;
    T  sxi = sqrt(1-sqr(xi));
    T    w = (ca*xi + sa*sxi) * sqrt(1-sqr(zeta));
    T    v = (sa*xi - ca*sxi) * zeta;
    T  xt2 = (s2a*p.px + sqr(sa)*(2*pz - k0q*xr)) * xr*sqr(_ptt) / (w - v);
    T  dxs = asinc(xt2*k0q)*xt2;

    // eq. 126 in Forest06 with modif. from Sagan
    p.x  = xt1/(dpx + sqrt(pw2 - sqr(npx))) - rho;
    p.px = npx;
    p.y += dxs*p.py;
    p.t  = p.t - dxs*(1/m.beta+p.pt) + (1-m.T)/m.beta*ld;
  }
  mdump(1);
}
#endif

// --- rbend ---

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void rbend_thick (cflw<M> &m, num_t lw, int is)
{
  if (!fchk(R(m.knl[0]), minang)) return strex_drift<M>(m, lw, is); // no field (k0 l: angle)
  if (mad::fabs(R(m.knl[0]))*std::abs(lw*m.charge) < rbend_kmin) return bend_thick_ds<M>(m, lw, is);

  mdump(0);
  P ld   = (fchk(m.eld, 0.0) ? R(m.eld) : R(m.el))*lw;
  P k0q  = R(m.knl[0])/R(m.el)*(m.edir*m.charge);
  P k0lq = R(m.knl[0])*lw*m.charge*m.edir; // order of the Lua map

  FOR(i,m.npar) {
    M p(m,i);
    T  npx = p.px - k0lq;
    T  pw2 = 1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.py);
    T   pz = sqrt(pw2 - sqr(p.px));
    T  pzs = sqrt(pw2 - sqr(npx));

    T dnpx = npx - p.px;
    T  dpz = -dnpx*(npx + p.px)/(pzs + pz);
    T   na = p.px*dpz - pz*dnpx;
    T   da = pz*pzs + p.px*npx;
    T  dxs = atan2(na, da)/k0q;

    // eq. 126 in Forest06
    p.x += dpz/k0q;
    p.px = npx;
    p.y += dxs*p.py;
    p.t  = p.t - dxs*(1/m.beta+p.pt) + (1-m.T)/m.beta*ld;
  }
  mdump(1);
}

#if 0
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void rbend_thick_ds (cflw<M> &m, num_t lw, int is)
{                                               (void)is;
  if (!m.charge) return strex_drift<M>(m, lw, is);

  mdump(0);
  P l    = R(m.el)*lw;
  P ld   = (fchk(m.eld, 0.0) ? R(m.eld) : R(m.el))*lw;
  P k0q  = R(m.knl[0])/R(m.el)*(m.edir*m.charge);
  P k0lq = R(m.knl[0])*(lw    * m.edir*m.charge);

  FOR(i,m.npar) {
    M p(m,i);
    T  npx = p.px - k0lq;
    T  pw2 = 1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.py);
    T _ptt = invsqrt(pw2);
    T   xi = p.px*_ptt;
    T zeta =  npx*_ptt;
    T  xtd = xi*sqrt(1-sqr(zeta)) + zeta*sqrt(1-sqr(xi));
    T   xt = l*(2*p.px - k0lq)*sqr(_ptt) / xtd;
    T  dxs = asinc(xt*k0q)*xt;

    // eq. 126 in Forest06 with modif. from Sagan
    p.x += l*(2*p.px - k0lq) / (sqrt(pw2 - sqr(p.px)) + sqrt(pw2 - sqr(npx)));
    p.px = npx;
    p.y += dxs*p.py;
    p.t  = p.t - dxs*(1/m.beta+p.pt) + (1-m.T)/m.beta*ld;
  }
  mdump(1);
}
#endif

// --- quadrupole ---

template <typename T>
inline void quad_coefficients (const T &rho, const T &a, int mo,
                              T &c0, T &c1, T &s0, T &s1)
{
  if (mad::fabs(rho) >= 1e-6) {
    T z = sqrt(rho);
    auto [sf_,cf_] = sincosq (z);
    auto [sd_,cd_] = sincoshq(z);
    T sf=sf_, cf=cf_, sd=sd_, cd=cd_;
    c0 = (cf+cd)*.5; c1 = a*(cf-cd)/(2*z);
    s0 = (sf+sd)*.5; s1 = a*(sf-sd)/(2*z);
    return;
  }

  // F_j(rho) = sum rho^n/(4n+j)! is regular at zero field.
  c0 = 1.; s0 = 1.; c1 = .5; s1 = 1./6;
  num_t v0=1., v1=1., v2=.5, v3=1./6;
  T pw(rho); pw = rho;
  for (int n=1; n<=mo+8; ++n) {
    if (!fchk(pw,0.)) break;
    num_t z = 4*n;
    v0 /= ((z-3)*(z-2)*(z-1)* z   );
    v1 /= ((z-2)*(z-1)* z   *(z+1));
    v2 /= ((z-1)* z   *(z+1)*(z+2));
    v3 /= ( z   *(z+1)*(z+2)*(z+3));
    c0 += v0*pw; s0 += v1*pw; c1 += v2*pw; s1 += v3*pw;
    pw = pw*rho;
  }
  c1 = -a*c1; s1 = -a*s1;
}

// uniform field (dipole terms in the exact map): cm(K) = F2 - a F4 K, sm(K) = F3 - a F5 K.
template <typename T>
inline void quad_coefficientsd (const T &rho, const T &a, int mo,
                               T &cm0, T &cm1, T &sm0, T &sm1)
{
  if (mad::fabs(rho) >= 1e-6) {
    T z = sqrt(rho);
    auto [sf_,cf_] = sincosmq (z); // (sinc-1)/z, (cos-1)/z
    auto [sd_,cd_] = sincoshmq(z); // (sinhc-1)/z, (cosh-1)/z
    T sf=sf_, cf=cf_, sd=sd_, cd=cd_;
    cm0 = (cd-cf)*.5; cm1 = -a*(cf+cd)/(2*z);
    sm0 = (sd-sf)*.5; sm1 = -a*(sf+sd)/(2*z);
    return;
  }

  cm0 = .5; sm0 = 1./6; cm1 = 1./24; sm1 = 1./120;
  num_t v2=.5, v3=1./6, v4=1./24, v5=1./120;
  T pw(rho); pw = rho;
  for (int n=1; n<=mo+8; ++n) {
    if (!fchk(pw,0.)) break;
    num_t z = 4*n;
    v2 /= ((z-1)* z   *(z+1)*(z+2));
    v3 /= ( z   *(z+1)*(z+2)*(z+3));
    v4 /= ((z+1)*(z+2)*(z+3)*(z+4));
    v5 /= ((z+2)*(z+3)*(z+4)*(z+5));
    cm0 += v2*pw; sm0 += v3*pw; cm1 += v4*pw; sm1 += v5*pw;
    pw = pw*rho;
  }
  cm1 = -a*cm1; sm1 = -a*sm1;
}

// drift residual left by the quadratic map, q = (px^2+py^2)/P^2, u = sqrt(1-q):
//   x, y: f = 1/u-1 = q/(u(1+u)),  t: g = f-q/2 = q^2 (u+2)/(2u(1+u)^2)  (forms stable at small q).
// Series: one expansion of 1/u gives f and g, their constant terms by the stable forms.
template <typename M, typename T=M::T, typename P=M::P>
inline void drift_quad_adj (cflw<M> &m, const P &l)
{
  if (!fchk(l,minlen)) return;
  FOR(i,m.npar) {
    M p(m,i);
    const auto &pt = p.pt;
    T ip = invsqrt(1+2/m.beta*pt+sqr(pt));
    T q = (sqr(p.px)+sqr(p.py))*sqr(ip);
    if constexpr (std::is_same_v<T,num_t>) {
      T u = sqrt(1-q);
      T den = u*(1+u);
      T dl = ip*q*l/den;
      p.x += p.px*dl;
      p.y += p.py*dl;
      p.t -= l*(1/m.beta+pt)*ip*sqr(q)*(u+2)/(2*den*(1+u));
    } else {
      num_t q0 = fval(q), u0 = std::sqrt(1-q0), d0 = u0*(1+u0);
      T f = invsqrt(1-q), w = ip*l;
      mad_tpsa_seti(f.ptr(), 0, 0, q0/d0);
      T g = f-q/2;
      mad_tpsa_seti(g.ptr(), 0, 0, sqr(q0)*(u0+2)/(2*d0*(1+u0)));
      T dl = w*f;
      p.x += p.px*dl;
      p.y += p.py*dl;
      p.t -= (1/m.beta+pt)*(w*g);
    }
  }
}

// dipole terms in the exact map: px' = -kx x - b, py' = -ky y - bs. The field is the one of a pure
// quadrupole around its centre (-x0,-y0): shifted coordinates if it is closer than quad_cmax (rounding
// below 4e-17 m), else the solution regular at k = 0, x1 = integral of x for J.
const num_t quad_cmax = 0.2; // [m]

template <typename M, typename P=M::P, typename R=M::R>
inline int quad_centre (cflw<M> &m) // 0: no dipole, 1: close centre, 2: far centre
{
  if (!(fchk(R(m.knl[0]),0.) || fchk(R(m.ksl[0]),0.))) return 0;
  num_t kn  = fval(R(m.knl[1])), ks  = fval(R(m.ksl[1]));
  num_t kn0 = fval(R(m.knl[0])), ks0 = fval(R(m.ksl[0]));
  num_t lim = quad_cmax*(kn*kn+ks*ks);
  return lim > 0 && std::abs(kn*kn0+ks*ks0) <= lim && std::abs(kn*ks0-ks*kn0) <= lim ? 1 : 2;
}

template <typename M, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void quad_shift (cflw<M> &m, P &x0, P &y0)
{
  P kn (R(m.knl[1])), ks (R(m.ksl[1])); kn = R(m.knl[1]); ks = R(m.ksl[1]);
  P kn0(R(m.knl[0])), ks0(R(m.ksl[0])); kn0 = R(m.knl[0]); ks0 = R(m.ksl[0]);
  P d = (kn*kn)+(ks*ks);
  x0 = (kn*kn0+ks*ks0)/d;
  y0 = (kn*ks0-ks*kn0)/d;
}

// quadrupole with angle (straight body between the pole faces, as an rbend): the reference runs along the
// arc eld, the body along the chord el
template <typename M, typename P=M::P, typename R=M::R>
inline void quad_tref (cflw<M> &m, num_t lw)
{
  if (!fchk(m.eld, 0.0) || m.T) return;
  P d = (R(m.eld)-R(m.el))*(lw/m.beta);
  FOR(i,m.npar) { M p(m,i); p.t += d; }
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void quad_thick (cflw<M> &m, num_t lw, int is)
{                                           (void)is;
  mdump(0);
  P l = R(m.el)*lw;
  P k = R(m.k1)*(m.charge*m.edir);
  int ws = fval(k) < 0 ? -1 : 1;
  P w = k*ws;
  auto body = [&]<int D>(const P &u, const P &v) { // D: see quad_centre
    FOR(i,m.npar) {
      M p(m,i);
      const auto &pt = p.pt;
      if constexpr (D == 1) p.x += u, p.y += v;
      T ip = invsqrt(1+2/m.beta*pt+sqr(pt));
      T z = ip*(l*l*w);
      auto [sx_,cx_] = sincosq (z);
      auto [sy_,cy_] = sincoshq(z);
      T sx=sx_, cx=cx_, sy=sy_, cy=cy_;
      T mx1 = ip*sx*l, mx2 = -sx*l*w;
      T my1 = ip*sy*l, my2 =  sy*l*w;
      if (ws < 0) swap(cx,cy), swap(mx1,my1), swap(mx2,my2);

      T nx = p.x*cx+p.px*mx1, npx = p.x*mx2+p.px*cx;
      T ny = p.y*cy+p.py*my1, npy = p.y*my2+p.py*cy;
      T pp = (1/m.beta+pt)*ip;
      if constexpr (D == 2) { const P &b = u, &bs = v;
        auto [smx_,cmx_] = sincosmq (z);
        auto [smy_,cmy_] = sincoshmq(z);
        T smx=-smx_, cmx=-cmx_, smy=smy_, cmy=cmy_; // (1-sinc)/z, (1-cos)/z
        T lsx = l*sx, lsy = l*sy; P l2 = l*l;
        if (ws < 0) swap(lsx,lsy), swap(smx,smy), swap(cmx,cmy);
        T ax = ip*l2*cmx, ay = ip*l2*cmy;
        T x1 = lsx*p.x + ax*p.px - ip*l2*l*smx*b;
        T y1 = lsy*p.y + ay*p.py - ip*l2*l*smy*bs;
        nx = nx - ax*b; npx = npx - lsx*b;
        ny = ny - ay*bs; npy = npy - lsy*bs;
        T J = (l*((sqr(p.px)+sqr(p.py))*ip+k*(sqr(p.x)-sqr(p.y)))
               +nx*npx-p.x*p.px+ny*npy-p.y*p.py)*.5;
        J = J + (2*l*(b*p.x+bs*p.y)-b*x1-bs*y1)*.5;
        p.t = p.t+l*((1-m.T)/m.beta-pp)-pp*ip*J/2;
      } else {
        // J = integral (px^2+py^2)/P ds along the quadratic flow.
        T J = (l*((sqr(p.px)+sqr(p.py))*ip+k*(sqr(p.x)-sqr(p.y)))
               +nx*npx-p.x*p.px+ny*npy-p.y*p.py)*.5;
        p.t = p.t+l*((1-m.T)/m.beta-pp)-pp*ip*J/2;
      }
      p.x=nx; p.px=npx; p.y=ny; p.py=npy;
      if constexpr (D == 1) p.x -= u, p.y -= v;
    }
  };

  switch (quad_centre(m)) {
  case 0 : body.template operator()<0>(k, k); break;
  case 1 : { P x0(k), y0(k); quad_shift(m, x0, y0);
             body.template operator()<1>(x0, y0); break; }
  default: { P b0 = R(m.knl[0])/R(m.el), bs0 = -R(m.ksl[0])/R(m.el);
             P b = b0*(m.charge*m.edir), bs = bs0*(m.charge*m.edir);
             body.template operator()<2>(b, bs); }
  }
  quad_tref<M>(m, lw);
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void quad_kick (cflw<M> &m, num_t lw, int is)
{                                          (void)is;

  num_t dw = is == 0 ? 1./2 : 1.; // drift weight
  P l   = R(m.el)*lw;
  P ldw = l*dw;

  // no field but k1 and dipole (exact map): null kick, adj(l/2) adj(l/2) = adj(l)
  if (m.nmul <= 2 && !fchk(R(m.ksl[1]),0.)) {
    drift_quad_adj<M>(m, l); return;
  }

  if (is >= 0) drift_quad_adj<M>(m, ldw);

  mdump(0);
  if (m.nmul > 0) {
    num_t wchg = lw*m.edir*m.charge;

    FOR (i,m.npar) {
      M p(m,i);
      T bx(p.x), by(bx);
      bxby(m, p.x, p.y, bx, by);

      p.px -= wchg*(by - R(m.knl[0]) - R(m.knl[1])*p.x); // dipole in the exact map
      p.py += wchg*(bx - R(m.ksl[0]) - R(m.knl[1])*p.y);
    }
  }
  mdump(1);

  if (is <= 0) drift_quad_adj<M>(m, ldw);
}

// slice of Gauss-Lobatto of the pure normal quadrupole (no multipole, dipole, skew, angle): the n kicks
// (drift residual, drift_quad_adj) and the n-1 thick maps (quad_thick) in one pass per particle. Each value
// is computed once where it is constant: the lengths for all the particles; 1/P, its square, 1/beta+pt and
// the terms of the time from them per particle; the matrices of a thick map per particle and distinct length
// (symmetric nodes: 1, 2, 2, 3 lengths for 3 to 6 nodes); px^2+py^2 per kick and the thick map after it (the
// kick changes x, y, t only). Same expressions and order of the operations: equal to the bit. false: not
// this case (generic loop)
const int quad_lob_nmax = 8; // nodes of the fused slice

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline bool quad_slice_lob (cflw<M> &m, num_t lw, int n, const num_t *d, const num_t *kw)
{
  if (m.dbg || m.nmul > 2 || fchk(R(m.ksl[1]),0.) || quad_centre(m) || (fchk(m.eld,0.0) && !m.T) ||
      n < 2 || n > quad_lob_nmax)
    return false;
  P k = R(m.k1)*(m.charge*m.edir);
  int ws = fval(k) < 0 ? -1 : 1;
  P w = k*ws;
  int bc = ws < 0 ? 3 : 0, bh = 3-bc; // matrix slots of the circular and hyperbolic planes (cx,mx1,mx2,cy,..)

  // lengths of the kicks (drift_quad_adj) and of the thick maps (quad_thick), ud: first one of its length
  std::optional<P> lk[quad_lob_nmax], ld[quad_lob_nmax], ad[quad_lob_nmax];
  bool kon[quad_lob_nmax];
  int  ud [quad_lob_nmax];
  FOR(j,n) { lk[j].emplace(R(m.el)*(lw*kw[j])); kon[j] = fchk(*lk[j],minlen); }
  FOR(j,n-1) {
    ud[j] = j; FOR(i,j) if (d[i] == d[j]) { ud[j] = i; break; }
    if (ud[j] == j) { ld[j].emplace(R(m.el)*(lw*d[j])); const P &l = *ld[j]; ad[j].emplace(l*l*w); }
  }

  FOR(i,m.npar) {
    M p(m,i);
    const auto &pt = p.pt;
    T ip  = invsqrt(1+2/m.beta*pt+sqr(pt));
    T ip2 = sqr(ip);
    T bp  = 1/m.beta+pt;
    T pp  = bp*ip;
    T ppi = pp*ip;
    T cpp = (1-m.T)/m.beta-pp;
    std::optional<T> qm[quad_lob_nmax][6]; // matrices by distinct length

    FOR(j,n) {
      bool th = j < n-1; // a thick map follows the kick
      if (!th && !kon[j]) break;
      T s2 = sqr(p.px)+sqr(p.py);

      if (kon[j]) { // drift_quad_adj
        const P &l = *lk[j];
        T q = s2*ip2;
        if constexpr (std::is_same_v<T,num_t>) {
          T u = sqrt(1-q);
          T den = u*(1+u);
          T dl = ip*q*l/den;
          p.x += p.px*dl;
          p.y += p.py*dl;
          p.t -= l*bp*ip*sqr(q)*(u+2)/(2*den*(1+u));
        } else {
          num_t q0 = fval(q), u0 = std::sqrt(1-q0), d0 = u0*(1+u0);
          T f = invsqrt(1-q), wl = ip*l;
          mad_tpsa_seti(f.ptr(), 0, 0, q0/d0);
          T g = f-q/2;
          mad_tpsa_seti(g.ptr(), 0, 0, sqr(q0)*(u0+2)/(2*d0*(1+u0)));
          T dl = wl*f;
          p.x += p.px*dl;
          p.y += p.py*dl;
          p.t -= bp*(wl*g);
        }
      }

      if (th) { // quad_thick, no dipole
        int u = ud[j];
        const P &l = *ld[u];
        auto &c = qm[u];
        if (!c[0]) {
          T z = ip*(*ad[u]);
          auto [sx_,cx_] = sincosq (z);
          auto [sy_,cy_] = sincoshq(z);
          T sx=sx_, sy=sy_;
          c[bc].emplace(cx_); c[bc+1].emplace(ip*sx*l); c[bc+2].emplace(-sx*l*w);
          c[bh].emplace(cy_); c[bh+1].emplace(ip*sy*l); c[bh+2].emplace( sy*l*w);
        }
        const T &cx = *c[0], &mx1 = *c[1], &mx2 = *c[2], &cy = *c[3], &my1 = *c[4], &my2 = *c[5];
        T nx = p.x*cx+p.px*mx1, npx = p.x*mx2+p.px*cx;
        T ny = p.y*cy+p.py*my1, npy = p.y*my2+p.py*cy;
        T J = (l*(s2*ip+k*(sqr(p.x)-sqr(p.y)))
               +nx*npx-p.x*p.px+ny*npy-p.y*p.py)*.5;
        p.t = p.t+l*cpp-ppi*J/2;
        p.x=nx; p.px=npx; p.y=ny; p.py=npy;
      }
    }
  }
  return true;
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void quad_thicks (cflw<M> &m, num_t lw, int is)
{                                            (void)is;
  mdump(0);
  P l = R(m.el)*lw;
  P kn = R(m.knl[1])/R(m.el)*(m.charge*m.edir);
  P ks = R(m.ksl[1])/R(m.el)*(m.charge*m.edir);
  auto body = [&]<int D>(const P &u, const P &v) { // D: see quad_centre
    FOR(i,m.npar) {
      M p(m,i);
      const auto &pt = p.pt;
      if constexpr (D == 1) p.x += u, p.y += v;
      T ip = invsqrt(1+2/m.beta*pt+sqr(pt));
      T a = ip*l*l;
      T an = a*kn, as = a*ks;
      T rho = sqr(an)+sqr(as);
      T c0(rho), c1(rho), s0(rho), s1(rho);
      int mo = 0;
      if constexpr (!std::is_same_v<T,num_t>) mo = pt.mo();
      quad_coefficients(rho,a,mo,c0,c1,s0,s1);
      T kx  = kn*p.x -ks*p.y , ky  = -ks*p.x -kn*p.y;
      T kpx = kn*p.px-ks*p.py, kpy = -ks*p.px-kn*p.py;
      T nx  = c0*p.x +c1*kx +l*ip*(s0*p.px+s1*kpx);
      T ny  = c0*p.y +c1*ky +l*ip*(s0*p.py+s1*kpy);
      T npx = c0*p.px+c1*kpx-l*(s0*kx+s1*(kn*kx-ks*ky));
      T npy = c0*p.py+c1*kpy-l*(s0*ky-s1*(ks*kx+kn*ky));
      T pp = (1/m.beta+pt)*ip;
      if constexpr (D == 2) { const P &b = u, &bs = v;
        T cm0(rho), cm1(rho), sm0(rho), sm1(rho);
        quad_coefficientsd(rho,a,mo,cm0,cm1,sm0,sm1);
        P kb = kn*b-ks*bs, kbs = -ks*b-kn*bs;
        P l2 = l*l;
        T x1 = l*(s0*p.x+s1*kx) + ip*l2*(cm0*p.px+cm1*kpx) - ip*l2*l*(sm0*b +sm1*kb );
        T y1 = l*(s0*p.y+s1*ky) + ip*l2*(cm0*p.py+cm1*kpy) - ip*l2*l*(sm0*bs+sm1*kbs);
        nx  = nx  - ip*l2*(cm0*b +cm1*kb );
        ny  = ny  - ip*l2*(cm0*bs+cm1*kbs);
        npx = npx - l*(s0*b +s1*kb );
        npy = npy - l*(s0*bs+s1*kbs);
        T J = (l*((sqr(p.px)+sqr(p.py))*ip+kn*(sqr(p.x)-sqr(p.y))-2*ks*p.x*p.y)
               +nx*npx-p.x*p.px+ny*npy-p.y*p.py)*.5;
        J = J + (2*l*(b*p.x+bs*p.y)-b*x1-bs*y1)*.5;
        p.t = p.t+l*((1-m.T)/m.beta-pp)-pp*ip*J/2;
      } else {
        T J = (l*((sqr(p.px)+sqr(p.py))*ip+kn*(sqr(p.x)-sqr(p.y))-2*ks*p.x*p.y)
               +nx*npx-p.x*p.px+ny*npy-p.y*p.py)*.5;
        p.t = p.t+l*((1-m.T)/m.beta-pp)-pp*ip*J/2;
      }
      p.x=nx; p.px=npx; p.y=ny; p.py=npy;
      if constexpr (D == 1) p.x -= u, p.y -= v;
    }
  };

  switch (quad_centre(m)) {
  case 0 : body.template operator()<0>(kn, kn); break;
  case 1 : { P x0(kn), y0(kn); quad_shift(m, x0, y0);
             body.template operator()<1>(x0, y0); break; }
  default: { P b0 = R(m.knl[0])/R(m.el), bs0 = -R(m.ksl[0])/R(m.el);
             P b = b0*(m.charge*m.edir), bs = bs0*(m.charge*m.edir);
             body.template operator()<2>(b, bs); }
  }
  quad_tref<M>(m, lw);
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void quad_kicks (cflw<M> &m, num_t lw, int is)
{                                           (void)is;

  num_t dw = is == 0 ? 1./2 : 1.; // drift weight
  P l   = R(m.el)*lw;
  P ldw = l*dw;

  if (is >= 0) drift_quad_adj<M>(m, ldw);

  mdump(0);
  if (m.nmul > 0) {
    num_t wchg = lw*m.edir*m.charge;

    FOR (i,m.npar) {
      M p(m,i);
      T bx(p.x), by(bx);
      bxby(m, p.x, p.y, bx, by);

      p.px -= wchg*(by - R(m.knl[0]) - R(m.knl[1])*p.x + R(m.ksl[1])*p.y); // dipole in the map
      p.py += wchg*(bx - R(m.ksl[0]) - R(m.knl[1])*p.y - R(m.ksl[1])*p.x);
    }
  }
  mdump(1);

  if (is <= 0) drift_quad_adj<M>(m, ldw);
}

// curved quadrupole (fast map): exact flow of the quadratic part at the momentum of each particle,
//   H2 = (px^2+py^2)/(2P) + (b - h P) x + (kx x^2 + ky y^2)/2,  P = 1+delta,
//   b = k0 q, kx = (k1 + h k0) q, ky = -k1 q, q = charge*edir, h the curvature of the reference.
// Time: t' = -(1/beta+pt)/P (1 + h x + (px^2+py^2)/(2 P^2)), with x1 the integral of x and J the one of
// (px^2+py^2)/P along the flow (as quad_thick). Left to the kick: the drift residual (drift_quad_adj),
// the kinetic curvature -h x (pz-P) and the field beyond the quadratic part.
// PTC [PUSHTKT7] takes the matrix at delta = 0 and the momentum dependence in the kick.
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void quad_thickh (cflw<M> &m, num_t lw, int is)
{                                            (void)is;
  mdump(0);
  P l  = R(m.el)*lw;
  P l2 = sqr(l);
  P h  = R(m.eh)*m.edir;
  P b0 = R(m.knl[0])/R(m.el)*m.edir*m.charge;
  P kx = (R(m.knl[1]) + h*R(m.knl[0]))/R(m.el)*m.edir*m.charge;
  P ky = -R(m.knl[1])/R(m.el)*m.edir*m.charge;
  int xs = fval(kx) < 0 ? -1 : 1;
  int ys = fval(ky) < 0 ? -1 : 1;
  P wx = kx*xs, wy = ky*ys;

  auto mat = [&](const auto &pt, auto &&use) { // matrix of the momentum pt, handed to use (no copy)
    T dp1 = sqrt(1 + 2/m.beta*pt + sqr(pt));
    T ip  = inv(dp1);
    T b   = b0 - h*dp1;
    T zx  = ip*(l2*wx);
    T zy  = ip*(l2*wy);
    auto [sx_ ,cx_ ] = xs > 0 ? sincosq (zx) : sincoshq (zx);
    auto [smx_,cmx_] = xs > 0 ? sincosmq(zx) : sincoshmq(zx); // (sinc-1)/z, (cos-1)/z or hyperbolic
    auto [sy_ ,cy_ ] = ys > 0 ? sincosq (zy) : sincoshq (zy);
    T sx=sx_, cx=cx_, sy=sy_, cy=cy_, smx=smx_*num_t(-xs), cmx=cmx_*num_t(-xs);
    T lsx  = l*sx;
    T mx12 = ip*lsx, mx21 = (lsx*wx)*num_t(-xs);
    T ax   = ip*(l2*cmx), ix = ip*(l2*l*smx);
    T my12 = ip*(l*sy), my21 = (l*sy*wy)*num_t(-ys);
    use(ip, b, cx, cy, mx12, mx21, my12, my21, lsx, ax, ix);
  };

  auto push = [&](M &p, const T &ip, const T &b, const T &cx, const T &cy, const T &mx12, const T &mx21,
                        const T &my12, const T &my21, const T &lsx, const T &ax, const T &ix) {
    const auto &pt = p.pt;
    T nx = p.x*cx + p.px*mx12 - ax*b, npx = p.x*mx21 + p.px*cx - lsx*b;
    T ny = p.y*cy + p.py*my12       , npy = p.y*my21 + p.py*cy;
    T x1 = lsx*p.x + ax*p.px - ix*b; // integral of x
    T J  = (l*((sqr(p.px)+sqr(p.py))*ip + kx*sqr(p.x) + ky*sqr(p.y) + 2*b*p.x)
            + nx*npx-p.x*p.px + ny*npy-p.y*p.py - b*x1)*.5;
    T pp = (1/m.beta+pt)*ip;
    p.t = p.t + l*((1-m.T)/m.beta-pp) - pp*(h*x1 + ip*J/2);
    p.x=nx; p.px=npx; p.y=ny; p.py=npy;
  };

  FOR (i,m.npar) { M p(m,i); mat(p.pt, [&](const auto&... v) { push(p, v...); }); }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void quad_kickh (cflw<M> &m, num_t lw, int is) // [KICKTKT7] without the momentum terms (in quad_thickh)
{                                           (void)is;
  num_t dw = is == 0 ? 1./2 : 1.; // drift weight
  P l   = R(m.el)*lw;
  P eh  = R(m.eh)*m.edir;
  P lh  = eh*l;
  P ldw = l*dw;
  P kxl = R(m.knl[1]) + eh*R(m.knl[0]);
  R kyl = R(m.knl[1]);

  if (is >= 0) drift_quad_adj<M>(m, ldw);

  mdump(0);
  bool cur = fchk(lh, minang); // curvature of the kinetic term
  P c = lh/2;

  if (m.nmul > 0 || cur) {
    num_t wchg = lw*m.edir*m.charge;

    FOR (i,m.npar) {
      M p(m,i);
      T bx(p.x), by(bx);
      T dp1 = sqrt(1 + 2/m.beta*p.pt + sqr(p.pt)); // 1+delta

      // kinetic term -eh*x*(pz-dp1) left by the matrix and the drift (eh*x*(px^2+py^2)/2 at second
      // order), each half by its generating function: explicit here, its adjoint after the kick
      // (closed form), hence symplectic and reversible
      if (cur) {
        T p2 = sqr(p.px) + sqr(p.py);
        T pz = sqrt(sqr(dp1) - p2);
        p.x  = p.x / (1 - c*p.px/pz);
        p.y += c*p.x*p.py/pz;
        p.t -= c*p.x*(1/m.beta+p.pt)*p2/((pz+dp1)*pz*dp1);
        p.px-= c*p2/(pz+dp1);
      }

      if (m.nmul > 0) { // field beyond the quadratic part of quad_thickh
        T rho = 1 + eh*p.x;

        if (m.snm) { // curved reference: field of the curved multipoles (as curex_kick)
          bxbyh(m, p.x, p.y, bx, by);
          p.px = p.px - wchg*(by*rho - R(m.knl[0]) - kxl*p.x);
        } else {     // no curved field (dipole alone, killed body): first order, -eh*k1*y^2/2
          bxby (m, p.x, p.y, bx, by);
          p.px = p.px - wchg*(by*rho - R(m.knl[0]) - kxl*p.x - 0.5*eh*kyl*sqr(p.y));
        }
        p.py += wchg*(bx*rho - kyl*p.y);
      }

      if (cur) { // adjoint half: px = px0 + c*(pz(px)-dp1) solved for px
        T a2 = sqr(dp1) - sqr(p.py);
        T b  = p.px - c*dp1;
        P c2 = 1 + sqr(c);
        T pz = (sqrt(c2*a2 - sqr(b)) - c*b)/c2;
        p.px = b + c*pz;
        T p2 = sqr(p.px) + sqr(p.py);
        p.t -= c*p.x*(1/m.beta+p.pt)*p2/((pz+dp1)*pz*dp1);
        p.y += c*p.x*p.py/pz;
        p.x  = p.x * (1 + c*p.px/pz);
      }
    }
  }
  mdump(1);

  if (is <= 0) drift_quad_adj<M>(m, ldw);
}

// --- solenoid ---

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void solen_thick (cflw<M> &m, num_t lw, int is)
{                                            (void)is;
  if (!m.charge) return strex_drift<M>(m, lw, is);

  mdump(0);
  P l    = R(m.el)*lw;
  P bsol = R(m.ks)*0.5*m.edir*m.charge;

  FOR (i,m.npar) {
    M p(m,i);
    T   xp  = p.px + bsol*p.y;
    T   yp  = p.py - bsol*p.x;
    T  l_pz = l*invsqrt(1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(xp) - sqr(yp));
    T  ang  = bsol*l_pz;

    T ca = cos(ang), sa = sin(ang), sc = sinc(ang);

    T lsc = sc*l_pz;
    T xt  = ca*p.x  + lsc*p.px;
    T pxt = ca*p.px - lsc*p.x *sqr(bsol);
    T yt  = ca*p.y  + lsc*p.py;
    T pyt = ca*p.py - lsc*p.y *sqr(bsol);

    p.x  = ca*xt  + sa*yt;
    p.px = ca*pxt + sa*pyt;
    p.y  = ca*yt  - sa*xt;
    p.py = ca*pyt - sa*pxt;
    p.t  = p.t - (1/m.beta+p.pt)*l_pz + (1-m.T)/m.beta*l;
  }
  mdump(1);
}

// --- eseptum ---

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void esept_thick (cflw<M> &m, num_t lw, int is)
{                                            (void)is;
  if (!m.echarge) return strex_drift<M>(m, lw, is);

  mdump(0);
  P l  = R(m.el)*lw;
  P kx = R(m.ex)*m.echarge/m.pc, ky = R(m.ey)*m.echarge/m.pc; // electric force: no edir

  FOR (i,m.npar) {
    M p(m,i);
    T  e1 = 1/m.beta+p.pt;
    T  dp = e1+kx*p.x+ky*p.y;
    T  lp = l*invsqrt(sqr(dp)-1/sqr(m.betgam)-sqr(p.px)-sqr(p.py));
    T   z = (sqr(kx)+sqr(ky))*sqr(lp);
    auto [shc_,chc_] = sincoshq (z);
    auto [sm_ ,cm_ ] = sincoshmq(z);
    T shc=shc_, sm=sm_, cm=cm_;
    T   S = lp*shc, C = sqr(lp)*cm, D = pow(lp,3)*sm;
    T  kp = kx*p.px+ky*p.py;
    T  dq = C*dp+D*kp, dpw = C*kp+S*dp;

    p.x  = p.x  + lp*p.px+kx*dq;
    p.y  = p.y  + lp*p.py+ky*dq;
    p.px = p.px + kx*dpw;
    p.py = p.py + ky*dpw;
    p.t  = p.t  - dpw+(1-m.T)/m.beta*l;
  }
  mdump(1);
}

// thin kick of esept_thick at first order in volt, paraxial (pz = 1+delta), see esept_kick in madl_dynmap.mad
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void esept_kick (cflw<M> &m, num_t lw, int is)
{
  if (!m.echarge) return;

  mdump(0);
  num_t bg2 = sqr(m.betgam), wchg = lw*m.echarge/m.pc; // electric force: no edir
  P kx = R(m.ex)*wchg, ky = R(m.ey)*wchg;

  FOR (i,m.npar) {
    M p(m,i);
    T e1 = 1/m.beta+p.pt;
    T pp = sqrt(sqr(e1) - 1/bg2); // 1+delta

    p.px = p.px + kx*e1/pp;
    p.py = p.py + ky*e1/pp;
    p.t  = p.t  + (kx*p.x + ky*p.y)/(bg2*pow(pp,3));
  }
  mdump(1);

  strex_kick<M>(m, lw, is);
}

// --- rfcavity ---

template <typename M, typename P=M::P, typename R=M::R> MAD_NOFMA // rfdf lag shift as the Lua map
inline void rfcav_kick (cflw<M> &m, num_t lw, int is)
{                                           (void)is;
  if (!m.charge) return;

  mdump(0);
  P w0 = R(m.freq)*twopi_clight;
  P vl = R(m.volt)*(lw*m.edir*m.charge/m.pc);

  FOR (i,m.npar) {
    M p(m,i);
    P w(w0), lag(R(m.lag)); w = w0, lag = R(m.lag); // ctor from tpsa: no copy
    if (m.rfdf && m.rfdf[i]) { // f' = f(1+rfdf), absolute phase kept
      lag += w0*(m.rfdf[i]*m.rfs/m.beta), w = w0*(1+m.rfdf[i]);
    }
    p.pt += vl*sin(lag - w*p.t);
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void rfcav_kickn (cflw<M> &m, num_t lw, int is)
{                                            (void)is;
  if (!m.charge) return;

  mdump(0);
  num_t wchg = lw*m.edir*m.charge;
  P w0 = R(m.freq)*twopi_clight;
  P vl = R(m.volt)*(wchg/m.pc);

  // phases per order: cos(p+ph), sin(p+ph) by angle addition with sa, ca (as madl_dynmap.mad)
  num_t cpn[nmul_max], spn[nmul_max], cps[nmul_max], sps[nmul_max];
  if (m.nmul > 0 && m.nrfp) FOR(i,m.nmul) {
    cpn[i] = cos(m.pnl[i]), spn[i] = sin(m.pnl[i]);
    cps[i] = cos(m.psl[i]), sps[i] = sin(m.psl[i]);
  }

  FOR (i,m.npar) {
    M p(m,i);
    P w(w0), lag(R(m.lag)); w = w0, lag = R(m.lag); // ctor from tpsa: no copy
    if (m.rfdf && m.rfdf[i]) { // f' = f(1+rfdf), absolute phase kept
      lag += w0*(m.rfdf[i]*m.rfs/m.beta), w = w0*(1+m.rfdf[i]);
    }
    T ph = lag - w*p.t;
    T sa = sin(ph), ca = cos(ph);
    T f(p.x); f = 1.;

    if (fchk(vl, 0)) {
      if (m.nbsl > 0) { // radial profile J0(k r) of the TM010 mode (as madl_dynmap.mad)
        T df(f), r2(f); df = 0., r2 = 1.;

        FOR(i,1,m.nbsl+1) {
          r2  = -r2*(sqr(w)/(4*sqr(i)));
          df +=  r2*(i*2);
          r2  =  r2*(sqr(p.x)+sqr(p.y));
          f  +=  r2;
        }

        T c1 = vl/w*df*ca;
        p.px += p.x*c1;
        p.py += p.y*c1;
      }

      p.pt += f*sa*vl;
    }

    if (m.nmul > 0 && !m.nrfp) { // one phase for the voltage and the multipoles (PTC KICKCAVR)
      T bx(p.x), by(bx), byt(bx);
      bxby(m, p.x, p.y, bx, by);

      p.px += wchg/m.pc*by*ca;
      p.py -= wchg/m.pc*bx*ca;

      by = -R(m.knl[m.nmul-1])/m.nmul;
      bx = -R(m.ksl[m.nmul-1])/m.nmul;
      RFOR(i,m.nmul-1) {
        byt = p.x*by - p.y*bx - R(m.knl[i])/(i+1);
        bx  = p.y*by + p.x*bx - R(m.ksl[i])/(i+1);
        by  = byt;
      }
      byt = p.x*by - p.y*bx;
      bx  = p.y*by + p.x*bx;
      by  = byt;

      p.pt -= wchg/m.pc*w*by*sa;
    } else
    if (m.nmul > 0) { // phases per order: pnl, psl are their offsets to the phase of the voltage,
                      // sign of the static multipole at phase 0; the one phase above is the
                      // offset pi. Kicks from the potential Re sum (k sin)(x+iy)^n/n
      T bx(p.x), by(bx), ux(bx), uy(bx), byt(bx);
      bx = 0., by = 0., ux = 0., uy = 0.;
      RFOR(i,m.nmul) {
        if (i < m.nmul-1) { // Horner products (zero at the top order)
          byt = p.x*by - p.y*bx;
          bx  = p.y*by + p.x*bx;
          by  = byt;
          byt = p.x*uy - p.y*ux;
          ux  = p.y*uy + p.x*ux;
          uy  = byt;
        }
        num_t tol = i ? minstr : minang; // k0 l: angle, higher orders: strengths
        if (fchk(R(m.knl[i]), tol)) { // zero orders: no phase, no kick
          by += R(m.knl[i])*(cpn[i]*ca - spn[i]*sa);
          uy += R(m.knl[i])*(spn[i]*ca + cpn[i]*sa)/(i+1);
        }
        if (fchk(R(m.ksl[i]), tol)) {
          bx += R(m.ksl[i])*(cps[i]*ca - sps[i]*sa);
          ux += R(m.ksl[i])*(sps[i]*ca + cps[i]*sa)/(i+1);
        }
      }
      byt = p.x*uy - p.y*ux;

      p.px -= wchg/m.pc*by;
      p.py += wchg/m.pc*bx;
      p.pt -= wchg/m.pc*w*byt;
    }
  }
  mdump(1);
}

// --- fringe maps ------------------------------------------------------------o

// must be identical to M.fringe in madl_dynmap.mad
enum {
 fringe_none  = 0,
 fringe_bend  = 1, fringe_mult  = 2 , fringe_qsad = 2+4,
 fringe_rfcav = 8, fringe_solen = 16, fringe_comb = 1+2, fringe_combqs = 1+2+4
};

template <typename M, typename P=M::P, typename R=M::R>
inline void adjust_time (cflw<M> &m)
{
  if (!fchk(m.el, minlen)) return;

  P Tl = (m.T-m.Tbak)/m.beta*R(m.el)*m.sdir;

  FOR (i,m.npar) {
    M p(m,i);
    p.t += Tl;
  }
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void cav_fringe (cflw<M> &m, num_t lw)
{
  if (!(fchk(m.el, minlen) && fchk(m.volt, minstr))) return;

  mdump(0);
  P w0 = R(m.freq)*twopi_clight;
  P vl = 0.5*lw/R(m.el)*(m.charge/m.pc)*m.edir*R(m.volt); // order of the Lua map

  FOR (i,m.npar) {
    M p(m,i);
    P w(w0), lag(R(m.lag)); w = w0, lag = R(m.lag); // ctor from tpsa: no copy
    if (m.rfdf && m.rfdf[i]) { // f' = f(1+rfdf), absolute phase kept
      lag += m.rfdf[i]*w0*m.rfs/m.beta, w = w0*(1+m.rfdf[i]);
    }
    T s1 = sin(lag - w*p.t);
    T c1 = cos(lag - w*p.t);

    p.px -= vl*s1*p.x;
    p.py -= vl*s1*p.y;
    p.pt += 0.5*vl*w*c1*(sqr(p.x) + sqr(p.y));
  }
  mdump(1);
}


#if 0  // version from LD & PTC (requires correct inversion for backtracking)
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R, typename V>
inline void bend_face (cflw<M> &m, num_t lw, const V &h)
{                                  (void)lw;
  if (!fchk(h, minang) || !(fchk(m.el, minlen) || fchk(m.knl[0], minang))) return; // k0 l: angle

  mdump(0);
  P k0hq = R(m.knl[0])/R(m.el)*(0.5*h*m.sdir*m.edir*m.charge);

  FOR (i,m.npar) {
    M p(m,i);
    if (m.sdir == 1) p.px += k0hq*sqr(p.x);

    T dpp      =  1 + 2/m.beta*p.pt + sqr(p.pt);
    T _pt2     =  1/(dpp - sqr(p.px));
    T xi       =  2*k0hq * sqrt(dpp)*_pt2;
    T dxi_px   =  2*p.px*xi         *_pt2;
    T dxi_ddel = -2     *xi*(1+p.pt)*_pt2;
    T y2       = sqr(p.y);

    p.x  /= 1-dxi_px*y2;
    p.px -= xi*y2;
    p.py -= 2*xi*p.x*p.y;
    p.t  += dxi_ddel*p.x*y2;

    if (m.sdir == -1) p.px += k0hq*sqr(p.x);
  }
  mdump(1);
}
#else  // version from J.Gray, slightly improves backtracking (review needed)
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R, typename V>
inline void bend_face (cflw<M> &m, num_t lw, const V &h)
{                                  (void)lw;
  if (!fchk(h, minang) || !(fchk(m.el, minlen) || fchk(m.knl[0], minang))) return; // k0 l: angle

  mdump(0);
  P k0hq = R(m.knl[0])/R(m.el)*(0.5*h*m.sdir*m.edir*m.charge);

  FOR (i,m.npar) {
    M p(m,i);
    if (m.sdir == 1) p.px += k0hq*sqr(p.x);

    // Same mixed-variable generator as the Lua map. Solve the implicit
    // incoming momentum for the inverse before undoing the horizontal kick.
    T dpp = 1 + 2/m.beta*p.pt + sqr(p.pt);
    T y2 = sqr(p.y), mom = sqrt(dpp);
    T _pt2 = 1/(dpp-sqr(p.px));
    T xi = 2*k0hq*mom*_pt2;
    T dxi_px = 2*p.px*xi*_pt2;

    if (m.sdir == -1) {
      T pxout(p.px), npx(p.px); pxout = p.px, npx = p.px;
      for (int it=0; it<3; it++) {
        _pt2 = 1/(dpp-sqr(npx));
        xi = 2*k0hq*mom*_pt2;
        dxi_px = 2*npx*xi*_pt2;
        npx -= (npx+xi*y2-pxout)/(1+dxi_px*y2);
      }
      p.px = npx;
      _pt2 = 1/(dpp-sqr(p.px));
      xi = 2*k0hq*mom*_pt2;
      dxi_px = 2*p.px*xi*_pt2;
    }

    T dxi_pt = xi*(1/m.beta+p.pt)*(1/dpp-2*_pt2);

    if (m.sdir == 1) {
      p.x  /= 1-dxi_px*y2;
      p.px -= xi*y2;
      p.py -= 2*xi*p.x*p.y;
      p.t  += dxi_pt*p.x*y2;
    } else {
      p.t  += dxi_pt*p.x*y2;
      p.py -= 2*xi*p.x*p.y;
      p.x  *= 1+dxi_px*y2;
      p.px += k0hq*sqr(p.x);
    }
  }
  mdump(1);
}
#endif

template <typename M, typename P=M::P, typename R=M::R, typename V> MAD_NOFMA
inline void mad8_wedge (cflw<M> &m, num_t lw, const V &e)
{                                   (void)lw;
  if (!(fchk(e, minang) || fchk(m.knl[1], minstr))) return;

  mdump(0);
  // gradient in the wedge of a straight pole face (hard edge limit, exact in e; MAD8 and
  // PTC: small angle limit e, e and 1.25e, 0.75e with the multipole fringe)
  num_t wc = (m.frng & fringe_mult) ? 0.25 : 0;
  num_t chg = m.charge;
  P k1s = sin(e)*R(m.knl[1])/R(m.el)*m.sdir; // kick inverted backward (edir cancels in e*k1)
  P ce2 = sqr(cos(e));
  P  c1 = (ce2+wc)*k1s, c2 = (1-wc)*k1s;   // order of the Lua map
  P cc1 = chg*c1, cc2 = chg*c2, cc22 = chg*c2*2;

  FOR (i,m.npar) {
    M p(m,i);
    p.px = p.px + cc1*sqr(p.x) - cc2*sqr(p.y);
    p.py = p.py - cc22*p.x*p.y;
  }
  mdump(1);
}

template <typename M, typename P=M::P, typename R=M::R, typename V>
inline void bend_ptch (cflw<M> &m, num_t lw, const V &a)
{                                  (void)lw;
  if (!fchk(a, 0.0) || !fchk(m.elc, 0.0)) return; // knobs of zero value: computed

  P dx = R(m.elc)*sin(m.sdir*m.edir*a/2);

  FOR (i,m.npar) {
    M p(m,i);
    p.x += dx;
  }
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R, typename V>
inline void bend_wedge (cflw<M> &m, num_t lw, const V &e)
{                                   (void)lw;
  if (!fchk(e, minang)) return;
  if (!fchk(m.knl[0], minang)) return yrotation<M>(m,m.sdir,-e); // k0 l: angle
  bool reg = mad::fabs(m.knl[0]) < minang; // field knob of zero value: regular form of atan2(b1 u, v)/b1

  mdump(0);
  P b1 = R(m.knl[0])/R(m.el)*(m.edir*m.charge);
  P we = e*m.sdir*m.edir;
  P sa = sin(we), ca = cos(we), s2a = sin(2*we);

  FOR (i,m.npar) {
    M p(m,i);
    T pzy = 1 + 2/m.beta*p.pt + sqr(p.pt) - sqr(p.py);
    T  pz = sqrt(pzy - sqr(p.px));
    T pzx = pz - b1*p.x;
    T npx = p.px*ca + pzx*sa;
    T pzs = sqrt(pzy - sqr(npx));
    T  cu = pz*ca - p.px*sa;
    T  su = p.px*ca + pz*sa;
    T  da = cu*pzs + su*npx;
    T dxs = p.x*sa/cu; // field-free plane intersection
    if (m.charge) {
      if (reg) { // atan(z)/z = asinc(z r) r, r = 1/sqrt(1+z^2), z = b1 u/v
        T uv = p.x*sa*(da+pzy)/(da*(pzs+cu));
        T  z = b1*uv;
        T  r = 1/sqrt(1 + sqr(z));
        dxs = uv*asinc(z*r)*r;
      } else
        dxs = atan2(b1*p.x*sa*(da+pzy), da*(pzs+cu))/b1;
    }

    p.x  *= ca + (p.px*s2a + sqr(sa)*(pz+pzx))/(pzs + cu);
    p.px  = npx;
    p.y  += dxs*p.py;
    p.t  -= dxs*(1/m.beta+p.pt);
  }
  mdump(1);
}

#if 0  // version from L.D. & PTC (requires correct inversion for backtracking)
template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void bend_fringe (cflw<M> &m, num_t lw)
{
  if (!(fchk(m.knl[0], minang))) return;

  mdump(0);
  P fh = 2*R(m.fint)*R(m.hgap);
  P b0 = R(m.knl[0])/abs(R(m.el))*(lw*m.sdir*m.edir*m.charge);
  P c2 = fh*b0;
  P fsad(fh);

  if (fval(fh)) fsad=1/(36*fh); else fsad = 0.;

  FOR (i,m.npar) {
    M p(m,i);
    T   dpp = 1 + 2/m.beta*p.pt + sqr(p.pt);
    T    pz = sqrt(dpp - sqr(p.px) - sqr(p.py));
    T   _pz = 1/pz;
    T  _pz2 = sqr(_pz);
    T  relp = invsqrt(dpp);
    T  tfac = -1/m.beta - p.pt;
    T    c3 = fsad*sqr(b0)*relp;

    T xp  = p.px/pz,  yp  = p.py/pz;
    T xyp = xp*yp  ,  yp2 = 1+sqr(yp);
    T xp2 = sqr(xp), _yp2 = 1/yp2;

    T fi0 = atan((xp*_yp2)) - c2*(1 + xp2*(1+yp2))*pz; // PTC: *pz (not /pz)
    T co2 = b0/sqr(cos(fi0));
    T co1 = co2/(1 + sqr(xp*_yp2))*_yp2;
    T co3 = co2*c2;

    T fi1 =    co1          - co3*2*xp*(1+yp2)*pz;
    T fi2 = -2*co1*xyp*_yp2 - co3*2*xp*xyp    *pz;
    T fi3 =                 - co3*(1 + xp2*(1+yp2)); // d/dpz

    T kx = fi1*(1+xp2)*_pz  + fi2*xyp*_pz      - fi3*xp;
    T ky = fi1*xyp*_pz      + fi2*yp2*_pz      - fi3*yp;
    T kz = fi1*tfac*xp*_pz2 + fi2*tfac*yp*_pz2 - fi3*tfac*_pz;

    if (m.sdir == 1) {
      T y  = 2*p.y / (1 + sqrt(1-2*ky*p.y));
      T y2 = sqr(y);

      p.x  += 0.5*kx*y2;
      p.py -= (4*c3*y2 + b0*tan(fi0))*y;
      p.t  += (0.5*kz  + c3*y2*sqr(relp)*tfac)*y2;
      p.y   = y;
    } else { // need to reverse y-dependence
      T y2 = sqr(p.y);

      p.x  -= 0.5*kx*y2;
      p.py += (4*c3*y2 + b0*tan(fi0))*p.y;
      p.t  -= (0.5*kz  + c3*y2*sqr(relp)*tfac)*y2;
      p.y  *= 0.5*(1 + sqrt(1-2*ky*p.y));
    }
  }
  mdump(1);
}
#else
// Physics model: E. Forest, S. C. Leemann and F. Schmidt,
// "Fringe Effects in MAD, Part I: Second-Order Fringe in MAD-X for the
// Module PTC", KEK Preprint 2005-109 (March 2006).
template <typename T, typename X, typename Y, typename P>
inline void bend_fringe_coefficients (const T &dpp, const X &px, const Y &py,
                                      const P &c2, const P &b0, const T &tfac,
                                      T &fi0, T *kx=nullptr, T *ky=nullptr,
                                      T *kz=nullptr)
{
  T   pz = sqrt(dpp - sqr(px) - sqr(py));
  T  _pz = 1/pz;

  T xp = px/pz, yp = py/pz;
  T yp2 = 1+sqr(yp);
  T xp2 = sqr(xp), _yp2 = 1/yp2;

  // The outer tan supplies (1+u^2); normalize it out to reproduce
  // Forest et al. Eq. (34), including inverse-rigidity scaling off momentum.
  T u = xp*_yp2, duy = -2*xp*yp*sqr(_yp2);
  T den = 1/(1+sqr(u));
  T v = (1+xp2*(1+yp2))*den;
  fi0 = atan(u)-c2*v*_pz;
  if (kx == nullptr) return;

  T xyp = xp*yp, _pz2 = sqr(_pz);
  T co2 = b0/sqr(cos(fi0));
  T dvx = (2*xp*(1+yp2)-2*u*_yp2*v)*den;
  T dvy = (2*xp*xyp-2*u*duy*v)*den;
  T fi1 = co2*(_yp2*den-c2*dvx*_pz);
  T fi2 = co2*(duy*den-c2*dvy*_pz);
  T fi3 = co2*c2*v*_pz2; // derivative at fixed xp, yp

  *kx = fi1*(1+xp2)*_pz  + fi2*xyp*_pz      - fi3*xp;
  *ky = fi1*xyp*_pz      + fi2*yp2*_pz      - fi3*yp;
  *kz = fi1*tfac*xp*_pz2 + fi2*tfac*yp*_pz2 - fi3*tfac*_pz;
}

// hard edge (fh = 0, no SAD term): fi0 = atan(u), tan(fi0) = u and b0/cos(fi0)^2 = b0 (1+u^2)
// exactly, the coefficients without atan, cos, tan; u = tan(fi0) (same as the Lua map)
template <typename T, typename X, typename Y, typename P>
inline void bend_fringe_hard (const T &dpp, const X &px, const Y &py, const P &b0, const T &tfac,
                              T &u, T *kx=nullptr, T *ky=nullptr, T *kz=nullptr)
{
  T   pz = sqrt(dpp - sqr(px) - sqr(py));
  T  _pz = 1/pz;
  T   xp = px*_pz, yp = py*_pz;
  T  yp2 = 1+sqr(yp);
  T _yp2 = 1/yp2;
  u = xp*_yp2;
  if (kx == nullptr) return;

  T xyp = xp*yp;
  T fi1 = b0*_yp2;
  T fi2 = -2*b0*xyp*sqr(_yp2);
  *kx = (fi1*(1+sqr(xp)) + fi2*xyp)*_pz;
  *ky = (fi1*xyp + fi2*yp2)*_pz;
  *kz = (fi1*xp + fi2*yp)*(tfac*sqr(_pz));
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R, typename V>
inline void bend_fringe (cflw<M> &m, num_t lw, const V &k0l) // k0l: integrated strength of the field
{
  if (!fchk(k0l, minang)) return;

  mdump(0);
  P fh = 2*R(m.fint)*R(m.hgap);
  P b0 = k0l/abs(R(m.el))*(lw*m.sdir*m.edir*m.charge);
  P c2 = fh*b0;
  P fsad(fh);

  // hard edge: fint*hgap of zero value, numbers and knobs (the SAD term in 1/fh has no limit at 0;
  // a knob is warned on the Lua side, see bend_fringe_knob in madl_dynmap.mad)
  bool hard = mad::fabs(fh) <= minlen;
  if (!hard) fsad=1/(36*fh); else fsad = 0.;

  if (hard) {
    FOR (i,m.npar) {
      M p(m,i);
      if (!fchk(p.y, minlen)) continue; // no effect: every term has a factor y
      T  dpp = 1 + 2/m.beta*p.pt + sqr(p.pt);
      T tfac = -1/m.beta - p.pt;
      T u(p.x), kx(p.x), ky(p.x), kz(p.x);

      if (m.sdir == 1) {
        bend_fringe_hard<T>(dpp, p.px, p.py, b0, tfac, u, &kx, &ky, &kz);
        T y  = 2*p.y / (1 + sqrt(1-2*ky*p.y));
        T y2 = sqr(y);

        p.x  += 0.5*kx*y2;
        p.py -= b0*u*y;
        p.t  += 0.5*kz*y2;
        p.y   = y;
      } else { // need to reverse y-dependence
        T y2 = sqr(p.y);

        bend_fringe_hard<T>(dpp, p.px, p.py, b0, tfac, u);
        for (int it = 0; it < 2; it++) {
          T npy = p.py + b0*u*p.y;
          bend_fringe_hard<T>(dpp, p.px, npy, b0, tfac, u);
        }
        T npy = p.py + b0*u*p.y;
        bend_fringe_hard<T>(dpp, p.px, npy, b0, tfac, u, &kx, &ky, &kz);

        p.x  -= 0.5*kx*y2;
        p.py += b0*u*p.y;
        p.t  -= 0.5*kz*y2;
        p.y  -= y2*ky/2;
      }
    }
    mdump(1);
    return;
  }

  // soft edge at the order k0 fh^2: orbit shift of the soft edge, generator csh px/pz, exact flow
  // (see bend_fringe in madl_dynmap.mad); fsh: attribute fshift (fshiftx), int s (theta - f) ds / fh^2,
  // pi^2/6 for a tanh profile (default), 1.5 for the linear ramp of SAD, 0: no shift
  P csh = -R(m.fsh)*sqr(fh)*b0;

  FOR (i,m.npar) {
    M p(m,i);
    if (m.sdir == -1) { // inverse of the shift first
      T dpp = 1 + 2/m.beta*p.pt + sqr(p.pt);
      T  pz = sqrt(dpp - sqr(p.px) - sqr(p.py));
      T  cz = -csh/(sqr(pz)*pz);
      p.x += cz*(dpp - sqr(p.py));
      p.y += cz*p.px*p.py;
      p.t -= cz*p.px*(1/m.beta + p.pt);
    }
    if (fchk(p.y, minlen)) { // no effect otherwise: every term below has a factor y
    T   dpp = 1 + 2/m.beta*p.pt + sqr(p.pt);
    T  relp = invsqrt(dpp);
    T  tfac = -1/m.beta - p.pt;
    T    c3 = fsad*sqr(b0)*relp;
    // soft edge at the order k0^2: generator c4 y^3 py, exact flow (see bend_fringe in madl_dynmap.mad)
    T    c4 = (lw*m.sdir/6.)*sqr(b0)*sqr(relp);
    T   c4t = 2*c4*tfac*sqr(relp);
    T fi0(p.x), kx(p.x), ky(p.x), kz(p.x);

    if (m.sdir == 1) {
      bend_fringe_coefficients<T>(dpp, p.px, p.py, c2, b0, tfac,
                                  fi0, &kx, &ky, &kz);
    } else {
      T w4 = 1 + 2*c4*sqr(p.y); // inverse of the order k0^2 first
      p.t  -= c4t*sqr(p.y)*p.y*p.py;
      p.py *= w4*sqrt(w4);
      p.y  *= invsqrt(w4);

      T y2 = sqr(p.y);

      // Recover the incoming py using only the fringe angle. The complete
      // coefficient set is evaluated once, at the final recovered momentum.
      bend_fringe_coefficients<T>(dpp, p.px, p.py, c2, b0, tfac, fi0);
      for (int it = 0; it < 2; it++) {
        T npy = p.py + (4*c3*y2 + b0*tan(fi0))*p.y;
        bend_fringe_coefficients<T>(dpp, p.px, npy, c2, b0, tfac, fi0);
      }
      T npy = p.py + (4*c3*y2 + b0*tan(fi0))*p.y;
      bend_fringe_coefficients<T>(dpp, p.px, npy, c2, b0, tfac,
                                  fi0, &kx, &ky, &kz);
    }

    if (m.sdir == 1) {
      T y  = 2*p.y / (1 + sqrt(1-2*ky*p.y));
      T y2 = sqr(y);

      p.x  += 0.5*kx*y2;
      p.py -= (4*c3*y2 + b0*tan(fi0))*y;
      p.t  += (0.5*kz  + c3*y2*sqr(relp)*tfac)*y2 + c4t*y2*y*p.py;
      T w4 = 1 - 2*c4*y2;
      p.py *= w4*sqrt(w4);
      p.y   = y*invsqrt(w4);
    } else { // need to reverse y-dependence
      T y2 = sqr(p.y);

      p.x  -= 0.5*kx*y2;
      p.py += (4*c3*y2 + b0*tan(fi0))*p.y;
      p.t  -= (0.5*kz  + c3*y2*sqr(relp)*tfac)*y2;
      p.y  -= y2*ky/2;
    }
    }
    if (m.sdir == 1) { // soft-edge shift last
      T dpp = 1 + 2/m.beta*p.pt + sqr(p.pt);
      T  pz = sqrt(dpp - sqr(p.px) - sqr(p.py));
      T  cz = csh/(sqr(pz)*pz);
      p.x += cz*(dpp - sqr(p.py));
      p.y += cz*p.px*p.py;
      p.t -= cz*p.px*(1/m.beta + p.pt);
    }
  }
  mdump(1);
}

template <typename M, typename R=M::R>
inline void bend_fringe (cflw<M> &m, num_t lw)
{
  bend_fringe<M>(m, lw, R(m.knl[0]));
}
#endif

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void qsad_fringe (cflw<M> &m, num_t lw)
{
  if (!(fchk(m.knl[1], minstr) || fchk(m.ksl[1], minstr))) return;
  if (!(fchk(m.f1    , minstr) || fchk(m.f2    , minstr))) return;

  mdump(0);

  if (mad::fabs(m.knl[1]) < minstr && mad::fabs(m.ksl[1]) < minstr &&
      fchk(m.knl[1], 0.0) && fchk(m.ksl[1], 0.0)) {
    // both gradients knobs of zero value: angle and strength singular, map regular in (c, s) = b2 (cos 2a,
    // sin 2a) and u = b2^2 (odd and even parts in b2), cosh(f1) and sinh(f1)/f1 as series in f1^2
    P c =  R(m.knl[1])/R(m.el)*m.edir;
    P s = -R(m.ksl[1])/R(m.el)*m.edir;
    P u = c*c + s*s;
    int n = int(ord(u))/2 + 1; // exact: u of order >= 2 in the knobs
    P g1 = -abs(R(m.f1))*R(m.f1)/24;
    P g2 =               R(m.f2)*m.sdir;

    FOR (i,m.npar) {
      M p(m,i);
      T _pz = invsqrt(1 + 2/m.beta*p.pt + sqr(p.pt));
      T  dt = (1/m.beta+p.pt)*_pz;

      T al = lw*m.charge*g1*_pz; // f1 = al b2
      T be =    m.charge*g2*_pz; // f2 = be b2
      T  w = al*al*u;
      T ch (w), sh (w), tk (w);  // cosh(al b2), sinh(al b2)/(al b2)
      ch = 1.; sh = 1.; tk = 1.;
      for (int k=1; k <= n; k++) {
        tk = tk*w/num_t((2*k-1)*(2*k)); ch = ch+tk; sh = sh+tk/num_t(2*k+1);
      }
      T S  = al*sh;              // sinh(al b2)/b2
      T he = ch - (al*u/2)*S;    // even part of (1+f1/2) exp(-f1)
      T ho = u*(al*ch/2 - S);    // b2 times its odd part

      p.t -= dt*(al*(c*(p.x*p.px - p.y*p.py) + s*(p.x*p.py + p.y*p.px)) +
                 be*_pz*(he*(c*(p.px*p.px - p.py*p.py) + 2.*s*(p.px*p.py)) +
                         ho*(p.px*p.px + p.py*p.py)))*_pz;

      T cx = c*p.x  + s*p.y , cpx = c*p.px + s*p.py;
      T sx = s*p.x  - c*p.y , spx = s*p.px - c*p.py;

      p.x  = ch*p.x  + S*cx + be*_pz*cpx;
      p.px = ch*p.px - S*cpx;
      p.y  = ch*p.y  + S*sx + be*_pz*spx;
      p.py = ch*p.py - S*spx;
    }

    mdump(1);
    return;
  }

  P b2 = R(m.knl[1])/R(m.el)*m.edir;
  P a (b2); a = 0.;
  if (mad::fabs(m.knl[1]) < minstr && mad::fabs(m.ksl[1]) < minstr) {
    // gradient as a knob of zero value: signed strength in its plane, regular at zero
    if (!fchk(m.knl[1], 0.0)) { b2 = R(m.ksl[1])/R(m.el)*m.edir; a = -M_PI_4; }
  } else {
    b2 = sqrt(sqr(R(m.knl[1]))+sqr(R(m.ksl[1])))/R(m.el)*m.edir;
    a  = -0.5*atan2(R(m.ksl[1]), R(m.knl[1]));
  }
  P bf1 = -abs(R(m.f1))*R(m.f1)*b2/24;   // order of the Lua map
  P bf2 =               R(m.f2)     *b2*m.sdir;
  P ca = cos(a), sa = sin(a);

  // Lee-Whiting formula, E. Forest ch 13.2.3, eq 13.33
  FOR (i,m.npar) {
    M p(m,i);
    T _pz = invsqrt(1 + 2/m.beta*p.pt + sqr(p.pt));
    T  dt = (1/m.beta+p.pt)*_pz;

    T  f1 = lw*m.charge*bf1*_pz;
    T  f2 =    m.charge*bf2*_pz;

    T nx  = ca*p.x  + sa*p.y;
    T npx = ca*p.px + sa*p.py;
    T ny  = ca*p.y  - sa*p.x;
    T npy = ca*p.py - sa*p.px;

    p.t  -= dt*((f1*nx + (1+f1/2)*exp(-f1)*f2*npx*_pz)*npx -
                (f1*ny + (1-f1/2)*exp( f1)*f2*npy*_pz)*npy)*_pz;

    nx  =  nx*exp( f1) + f2*npx*_pz;
    ny  =  ny*exp(-f1) - f2*npy*_pz;
    npx = npx*exp(-f1);
    npy = npy*exp( f1);

    p.x  = ca*nx  - sa*ny;
    p.px = ca*npx - sa*npy;
    p.y  = ca*ny  + sa*nx;
    p.py = ca*npy + sa*npx;
  }
  mdump(1);
}

template <typename M, typename T=M::T, typename P=M::P, typename R=M::R>
inline void mult_fringe (cflw<M> &m, num_t lw)
{
  int n = MIN(m.nmul,m.fmax);
  if (!n) return;

  mdump(0);
  bool reverse = m.sdir == -1;
  num_t  wchg = lw*m.charge*m.sdir;
  int   no_k1 = m.frng & fringe_bend;
  P     _l(R(m.el));

  if (fval(m.el)) _l = m.edir/R(m.el); else _l = m.edir;

  FOR (i,m.npar) {
    M p(m,i);
    T u(p.x), v(u), du(u), dv(u);
    T rx (u), ix (u);         rx = 1., ix =0.;
    T fx (u), fxx(u), fxy(u); fx = 0., fxx=0., fxy=0.;
    T fy (u), fyy(u), fyx(u); fy = 0., fyy=0., fyx=0.;
    T drx(u), dix(u);

    T _pz = invsqrt(1 + 2/m.beta*p.pt + sqr(p.pt));
    T _pz3 = sqr(_pz)*_pz;

    auto eval_fringe_terms = [&]() {
      rx = 1., ix = 0.;
      fx = 0., fxx = 0., fxy = 0.;
      fy = 0., fyy = 0., fyx = 0.;
    FOR (j,1,n+1) {
      drx = rx, dix = ix;
      rx = drx*p.x - dix*p.y;
      ix = drx*p.y + dix*p.x;

      num_t nj = -wchg/(4*(j+1)), nf = (j+2.)/j;
      P kj = R(m.knl[j-1])*_l, ksj = R(m.ksl[j-1])*_l;

      if (j == 1 && no_k1) {
        u  = nj*(       - ksj*ix );
        v  = nj*(       + ksj*rx );
        du = nj*(       - ksj*dix);
        dv = nj*(       + ksj*drx);
      } else {
        u  = nj*(kj*rx  - ksj*ix );
        v  = nj*(kj*ix  + ksj*rx );
        du = nj*(kj*drx - ksj*dix);
        dv = nj*(kj*dix + ksj*drx);
      }

      T dux =  j*du, dvx = j*dv;
      T duy = -j*dv, dvy = j*du;

      fx  = fx  +   u*p.x + nf*   v*p.y;   // order of the Lua map
      fy  = fy  +   u*p.y - nf*   v*p.x;
      fxx = fxx + dux*p.x + nf* dvx*p.y + u;
      fyy = fyy + duy*p.y - nf* dvy*p.x + u;
      fxy = fxy + duy*p.x + nf*(dvy*p.y + v);
      fyx = fyx + dux*p.y - nf*(dvx*p.x + v);
      }
    };

    eval_fringe_terms();
    if (reverse) {
      T xout(u), yout(u); xout = p.x, yout = p.y;
      FOR (it,0,3) {
        T a = 1-fxx*_pz, b = -fyx*_pz;
        T c = -fxy*_pz, d = 1-fyy*_pz;
        T det = a*d-b*c;
        T dx = p.x-fx*_pz-xout, dy = p.y-fy*_pz-yout;
        p.x -= (d*dx-c*dy)/det;
        p.y -= (a*dy-b*dx)/det;
        eval_fringe_terms();
      }
    }

    T    a = 1 - fxx*_pz;
    T    b =   - fyx*_pz;
    T    c =   - fxy*_pz;
    T    d = 1 - fyy*_pz;
    if (reverse) {
      T px(u), py(u); px = p.px, py = p.py;
      p.px = a*px + b*py;
      p.py = c*px + d*py;
      p.t -= (1/m.beta+p.pt)*(px*fx + py*fy)*_pz3;
    } else {
    T _det = 1/(a*d - b*c);
      T npx = (d*p.px - b*p.py)*_det;
    T npy = (a*p.py - c*p.px)*_det;

    p.x  -= fx*_pz;
    p.y  -= fy*_pz;
    p.px  = npx;
    p.py  = npy;
      p.t  += (1/m.beta+p.pt)*(npx*fx + npy*fy)*_pz3;
    }
  }
  mdump(1);
}

template <typename M, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void strex_fringe (cflw<M> &m, num_t lw)
{
  mdump(0);
  bool p =  m.pdir == lw;
  P    a = !m.pdir*(0.5*(fchk(m.ehd, 0.0) ? R(m.ehd) : R(m.eh))*
                        (fchk(m.eld, 0.0) ? R(m.eld) : R(m.el)) - R(m.e));

  if (m.sdir*lw == 1) { // 'forward entry' or 'backward exit'
    yrotation<M> (m, m.sdir,-R(m.e)  );
    bend_ptch<M> (m, 1     , R(m.a)*p);
    bend_face<M> (m, 1     , R(m.h)  );
    if (m.frng) {
      if (m.frng & fringe_bend) bend_fringe<M>(m, 1);
      if (m.frng & fringe_mult) mult_fringe<M>(m, 1);
      if (m.frng & fringe_qsad) qsad_fringe<M>(m, 1);
    }
    bend_wedge<M>(m, 1, a);
  } else {
    bend_wedge<M>(m,-1, a);
    if (m.frng) {
      if (m.frng & fringe_qsad) qsad_fringe<M>(m,-1);
      if (m.frng & fringe_mult) mult_fringe<M>(m,-1);
      if (m.frng & fringe_bend) bend_fringe<M>(m,-1);
    }
    bend_face<M> (m,-1     , R(m.h)  );
    bend_ptch<M> (m,-1     , R(m.a)*p);
    yrotation<M> (m,-m.sdir, R(m.e)  );
  }
  mdump(1);
}

// pole face of a wiggler, normal to the axis: step knl[0], ksl[0] of the dipole field (strength
// after the face minus before, along s); the dipole fringe acts in the plane normal to the field
template <typename M, typename P=M::P, typename R=M::R> MAD_NOFMA
inline void wigl_fringe (cflw<M> &m, num_t lw)
{
  if (!(m.frng & fringe_bend)) return;
  if (!fchk(m.ksl[0], minang)) { bend_fringe<M>(m, m.sdir*lw); return; }

  mdump(0);
  if (mad::fabs(m.knl[0]) < minang && mad::fabs(m.ksl[0]) < minang && !fchk(m.knl[0], 0.0)) {
    P a = 0*R(m.ksl[0]) - M_PI_2; // vertical field as a knob of zero value: signed strength, regular at zero
    P b = -a;
    srotation  <M>(m, a);
    bend_fringe<M>(m, m.sdir*lw, R(m.ksl[0]));
    srotation  <M>(m, b);
  } else {
    P a = -atan2(R(m.ksl[0]), R(m.knl[0]));
    P k = sqrt(sqr(R(m.knl[0])) + sqr(R(m.ksl[0])));
    P b = -a;
    srotation  <M>(m, a);
    bend_fringe<M>(m, m.sdir*lw, k);
    srotation  <M>(m, b);
  }
  mdump(1);
}

template <typename M, typename R=M::R>
inline void curex_fringe (cflw<M> &m, num_t lw)
{
  mdump(0);
  if (m.sdir*lw == 1) { // 'forward entry' or 'backward exit'
    yrotation<M> (m, m.sdir,-R(m.e));
    bend_face<M> (m, 1     , R(m.h));
    if (m.frng) {
      if (m.frng & fringe_bend) bend_fringe<M>(m, 1);
      if (m.frng & fringe_mult) mult_fringe<M>(m, 1);
      if (m.frng & fringe_qsad) qsad_fringe<M>(m, 1);
    }
    mad8_wedge<M>(m, 1, R(m.e));
    bend_wedge<M>(m, 1,-R(m.e));
  } else {
    bend_wedge<M>(m,-1,-R(m.e));
    mad8_wedge<M>(m,-1, R(m.e));
    if (m.frng) {
      if (m.frng & fringe_qsad) qsad_fringe<M>(m,-1);
      if (m.frng & fringe_mult) mult_fringe<M>(m,-1);
      if (m.frng & fringe_bend) bend_fringe<M>(m,-1);
    }
    bend_face<M> (m,-1     , R(m.h));
    yrotation<M> (m,-m.sdir, R(m.e));
  }
  mdump(1);
}

template <typename M, typename R=M::R> MAD_NOFMA // lag shift as the Lua map
inline void rfcav_fringe (cflw<M> &m, num_t lw)
{
  mdump(0);
  if (m.sdir*lw == 1) { // 'forward entry' or 'backward exit'
    ensure(m.Tbak < 0, "inconsistent totalpath when entering rfcavity");
    if (m.Tbak == -1)
      m.Tbak = m.T, m.T = 1, R(m.lag) -= R(m.freq)*abs(R(m.el))*(pi_clight/m.beta);
    else if (m.Tbak == -2)
      m.Tbak = m.T, m.T = 0;
    else // -3: killed body, no time of flight to adjust (refman kill_body)
      m.Tbak = m.T;
    if (lw == -1 && m.T != m.Tbak) adjust_time<M>(m);
    if (m.frng & fringe_rfcav)      cav_fringe<M>(m, 1);
  } else {
    if (m.frng & fringe_rfcav)      cav_fringe<M>(m,-1);
    if (lw == -1 && m.T != m.Tbak) adjust_time<M>(m);
    m.T = m.Tbak, m.Tbak = -1;
  }
  mdump(1);
}

// --- specializations --------------------------------------------------------o

// --- tilt & misalignment ---
void mad_trk_tilt_r (mflw_t *m, num_t lw) {
  assert(m && tolower(m->rflw.knd) == 'r');
  srotation<par_t>(m->rflw, lw*m->rflw.sdir, m->rflw.tlt);
}
void mad_trk_tilt_t (mflw_t *m, num_t lw) {
  assert(m && tolower(m->tflw.knd) == 't');
  srotation<map_t>(m->tflw, lw*m->tflw.sdir, m->tflw.tlt);
}
void mad_trk_tilt_p (mflw_t *m, num_t lw) {
  assert(m && tolower(m->pflw.knd) == 'p');
  srotation<prm_t>(m->pflw, lw*m->pflw.sdir, tpsa_ref(m->pflw.tlt));
}

void mad_trk_misalign_r (mflw_t *m, num_t lw) {
  assert(m && tolower(m->rflw.knd) == 'r');
  misalign<par_t>(m->rflw, lw);
}
void mad_trk_misalign_t (mflw_t *m, num_t lw) {
  assert(m && tolower(m->tflw.knd) == 't');
  misalign<map_t>(m->tflw, lw);
}
void mad_trk_misalign_p (mflw_t *m, num_t lw) {
  assert(m && tolower(m->pflw.knd) == 'p');
  misalign<prm_t>(m->pflw, lw);
}

// -- fringe maps ---

void mad_trk_strex_fringe_r (mflw_t *m, num_t lw) {
  assert(m && tolower(m->rflw.knd) == 'r');
  strex_fringe<par_t>(m->rflw, lw);
}
void mad_trk_curex_fringe_r (mflw_t *m, num_t lw) {
  assert(m && tolower(m->rflw.knd) == 'r');
  curex_fringe<par_t>(m->rflw, lw);
}
void mad_trk_rfcav_fringe_r (mflw_t *m, num_t lw) {
  assert(m && tolower(m->rflw.knd) == 'r');
  rfcav_fringe<par_t>(m->rflw, lw);
}
void mad_trk_wigl_fringe_r (mflw_t *m, num_t lw) {
  assert(m && tolower(m->rflw.knd) == 'r');
  wigl_fringe<par_t>(m->rflw, lw);
}

void mad_trk_strex_fringe_t (mflw_t *m, num_t lw) {
  assert(m && tolower(m->tflw.knd) == 't');
  strex_fringe<map_t>(m->tflw, lw);
}
void mad_trk_curex_fringe_t (mflw_t *m, num_t lw) {
  assert(m && tolower(m->tflw.knd) == 't');
  curex_fringe<map_t>(m->tflw, lw);
}
void mad_trk_rfcav_fringe_t (mflw_t *m, num_t lw) {
  assert(m && tolower(m->tflw.knd) == 't');
  rfcav_fringe<map_t>(m->tflw, lw);
}
void mad_trk_wigl_fringe_t (mflw_t *m, num_t lw) {
  assert(m && tolower(m->tflw.knd) == 't');
  wigl_fringe<map_t>(m->tflw, lw);
}

void mad_trk_strex_fringe_p (mflw_t *m, num_t lw) {
  assert(m && tolower(m->pflw.knd) == 'p');
  strex_fringe<prm_t>(m->pflw, lw);
}
void mad_trk_curex_fringe_p (mflw_t *m, num_t lw) {
  assert(m && tolower(m->pflw.knd) == 'p');
  curex_fringe<prm_t>(m->pflw, lw);
}
void mad_trk_rfcav_fringe_p (mflw_t *m, num_t lw) {
  assert(m && tolower(m->pflw.knd) == 'p');
  rfcav_fringe<prm_t>(m->pflw, lw);
}
void mad_trk_wigl_fringe_p (mflw_t *m, num_t lw) {
  assert(m && tolower(m->pflw.knd) == 'p');
  wigl_fringe<prm_t>(m->pflw, lw);
}

// --- patches ---

void mad_trk_xrotation_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  xrotation<par_t>(m->rflw, lw, 0.); (void)is;
}
void mad_trk_yrotation_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  yrotation<par_t>(m->rflw, lw, 0.); (void)is;
}
void mad_trk_srotation_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  srotation<par_t>(m->rflw, lw, 0.); (void)is;
}
void mad_trk_translate_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  translate<par_t>(m->rflw, lw); (void)is;
}
void mad_trk_changeref_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  changeref<par_t>(m->rflw, lw); (void)is;
}

void mad_trk_xrotation_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  xrotation<map_t>(m->tflw, lw, 0.); (void)is;
}
void mad_trk_yrotation_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  yrotation<map_t>(m->tflw, lw, 0.); (void)is;
}
void mad_trk_srotation_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  srotation<map_t>(m->tflw, lw, 0.); (void)is;
}
void mad_trk_translate_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  translate<map_t>(m->tflw, lw); (void)is;
}
void mad_trk_changeref_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  changeref<map_t>(m->tflw, lw); (void)is;
}

void mad_trk_xrotation_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  xrotation<prm_t>(m->pflw, lw, 0.); (void)is;
}
void mad_trk_yrotation_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  yrotation<prm_t>(m->pflw, lw, 0.); (void)is;
}
void mad_trk_srotation_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  srotation<prm_t>(m->pflw, lw, 0.); (void)is;
}
void mad_trk_translate_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  translate<prm_t>(m->pflw, lw); (void)is;
}
void mad_trk_changeref_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  changeref<prm_t>(m->pflw, lw); (void)is;
}

// --- DKD straight ---

void mad_trk_strex_drift_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  strex_drift<par_t>(m->rflw,lw,is);
}
void mad_trk_strex_kick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  strex_kick<par_t>(m->rflw,lw,is);
}
void mad_trk_strex_kickhs_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  strex_kickhs<par_t>(m->rflw,lw,is);
}

void mad_trk_strex_drift_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  strex_drift<map_t>(m->tflw,lw,is);
}
void mad_trk_strex_kick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  strex_kick<map_t>(m->tflw,lw,is);
}
void mad_trk_strex_kickhs_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  strex_kickhs<map_t>(m->tflw,lw,is);
}

void mad_trk_strex_drift_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  strex_drift<prm_t>(m->pflw,lw,is);
}
void mad_trk_strex_kick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  strex_kick<prm_t>(m->pflw,lw,is);
}
void mad_trk_strex_kickhs_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  strex_kickhs<prm_t>(m->pflw,lw,is);
}

// --- DKD curved ---

void mad_trk_curex_drift_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  curex_drift<par_t>(m->rflw,lw,is);
}
void mad_trk_curex_kick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  curex_kick<par_t>(m->rflw,lw,is);
}

void mad_trk_curex_drift_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  curex_drift<map_t>(m->tflw,lw,is);
}
void mad_trk_curex_kick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  curex_kick<map_t>(m->tflw,lw,is);
}

void mad_trk_curex_drift_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  curex_drift<prm_t>(m->pflw,lw,is);
}
void mad_trk_curex_kick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  curex_kick<prm_t>(m->pflw,lw,is);
}

// --- sbend ---

void mad_trk_sbend_thick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  sbend_thick<par_t>(m->rflw,lw,is);
}
void mad_trk_sbend_kick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  curex_kick<par_t>(m->rflw,lw,is,true);
}

void mad_trk_sbend_thick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  sbend_thick<map_t>(m->tflw,lw,is);
}
void mad_trk_sbend_kick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  curex_kick<map_t>(m->tflw,lw,is,true);
}

void mad_trk_sbend_thick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  sbend_thick<prm_t>(m->pflw,lw,is);
}
void mad_trk_sbend_kick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  curex_kick<prm_t>(m->pflw,lw,is,true);
}

// --- rbend ---

void mad_trk_rbend_thick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  rbend_thick<par_t>(m->rflw,lw,is);
}
void mad_trk_rbend_kick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  strex_kick<par_t>(m->rflw,lw,is,true);
}

void mad_trk_rbend_thick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  rbend_thick<map_t>(m->tflw,lw,is);
}
void mad_trk_rbend_kick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  strex_kick<map_t>(m->tflw,lw,is,true);
}

void mad_trk_rbend_thick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  rbend_thick<prm_t>(m->pflw,lw,is);
}
void mad_trk_rbend_kick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  strex_kick<prm_t>(m->pflw,lw,is,true);
}

// --- quadrupole ---

void mad_trk_quad_thick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_thick<par_t>(m->rflw,lw,is);
}
void mad_trk_quad_thicks_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_thicks<par_t>(m->rflw,lw,is);
}
void mad_trk_quad_thickh_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_thickh<par_t>(m->rflw,lw,is);
}
void mad_trk_quad_kick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_kick<par_t>(m->rflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kicks_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_kicks<par_t>(m->rflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kickh_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_kickh<par_t>(m->rflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kick__r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_kick<par_t>(m->rflw,lw,is);
}
void mad_trk_quad_kicks__r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_kicks<par_t>(m->rflw,lw,is);
}
void mad_trk_quad_kickh__r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  quad_kickh<par_t>(m->rflw,lw,is);
}

void mad_trk_quad_thick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_thick<map_t>(m->tflw,lw,is);
}
void mad_trk_quad_thicks_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_thicks<map_t>(m->tflw,lw,is);
}
void mad_trk_quad_thickh_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_thickh<map_t>(m->tflw,lw,is);
}
void mad_trk_quad_kick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_kick<map_t>(m->tflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kicks_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_kicks<map_t>(m->tflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kickh_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_kickh<map_t>(m->tflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kick__t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_kick<map_t>(m->tflw,lw,is);
}
void mad_trk_quad_kicks__t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_kicks<map_t>(m->tflw,lw,is);
}
void mad_trk_quad_kickh__t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  quad_kickh<map_t>(m->tflw,lw,is);
}

void mad_trk_quad_thick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_thick<prm_t>(m->pflw,lw,is);
}
void mad_trk_quad_thicks_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_thicks<prm_t>(m->pflw,lw,is);
}
void mad_trk_quad_thickh_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_thickh<prm_t>(m->pflw,lw,is);
}
void mad_trk_quad_kick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_kick<prm_t>(m->pflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kicks_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_kicks<prm_t>(m->pflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kickh_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_kickh<prm_t>(m->pflw,lw,0); (void)is; // always yoshida
}
void mad_trk_quad_kick__p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_kick<prm_t>(m->pflw,lw,is);
}
void mad_trk_quad_kicks__p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_kicks<prm_t>(m->pflw,lw,is);
}
void mad_trk_quad_kickh__p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  quad_kickh<prm_t>(m->pflw,lw,is);
}

// --- solenoid ---

void mad_trk_solen_thick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  solen_thick<par_t>(m->rflw,lw,is);
}
void mad_trk_solen_thick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  solen_thick<map_t>(m->tflw,lw,is);
}
void mad_trk_solen_thick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  solen_thick<prm_t>(m->pflw,lw,is);
}

// --- eseptum ---

void mad_trk_esept_thick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  esept_thick<par_t>(m->rflw,lw,is);
}
void mad_trk_esept_thick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  esept_thick<map_t>(m->tflw,lw,is);
}
void mad_trk_esept_thick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  esept_thick<prm_t>(m->pflw,lw,is);
}

void mad_trk_esept_kick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  esept_kick<par_t>(m->rflw,lw,is);
}
void mad_trk_esept_kick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  esept_kick<map_t>(m->tflw,lw,is);
}
void mad_trk_esept_kick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  esept_kick<prm_t>(m->pflw,lw,is);
}

// --- rfcavity ---

void mad_trk_rfcav_kick_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  rfcav_kick<par_t>(m->rflw,lw,is);
}
void mad_trk_rfcav_kickn_r (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->rflw.knd) == 'r');
  rfcav_kickn<par_t>(m->rflw,lw,is);
}

void mad_trk_rfcav_kick_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  rfcav_kick<map_t>(m->tflw,lw,is);
}
void mad_trk_rfcav_kickn_t (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->tflw.knd) == 't');
  rfcav_kickn<map_t>(m->tflw,lw,is);
}

void mad_trk_rfcav_kick_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  rfcav_kick<prm_t>(m->pflw,lw,is);
}
void mad_trk_rfcav_kickn_p (mflw_t *m, num_t lw, int is) {
  assert(m && tolower(m->pflw.knd) == 'p');
  rfcav_kickn<prm_t>(m->pflw,lw,is);
}

// --- do nothing ---

void mad_trk_fnil (mflw_t *m, num_t lw, int is) {
  (void)m, (void)lw, (void)is;
}

// --- track one thick or thin slice ------------------------------------------o

void mad_trk_slice_one (mflw_t *m, num_t lw, trkfun *fun)
{
  fun(m, lw, 0.);
}

// --- track one Yoshida slice ------------------------------------------------o

const ssz_t yosh2_n   = 1;
const num_t yosh2_d[] = {0.5};
const num_t yosh2_k[] = {1};
const ssz_t yosh4_n   = 2;
const num_t yosh4_d[] = { 0x1.59e8b6eb96339p-1,-0x1.67a2dbae58ce4p-3 };
const num_t yosh4_k[] = { 0x1.59e8b6eb96339p+0,-0x1.b3d16dd72c672p+0 };
const ssz_t yosh6_n   = 4;
const num_t yosh6_d[] = { 0x1.91abc4988937bp-2, 0x1.052468fb75c74p-1,
                         -0x1.e25bd194051b9p-2, 0x1.199cec1241558p-4 };
const num_t yosh6_k[] = { 0x1.91abc4988937bp-1, 0x1.e2743579895b4p-3,
                         -0x1.2d7c6f7933b93p+0, 0x1.50b00cfb7be3ep+0 };
const ssz_t yosh8_n   = 8;
const num_t yosh8_d[] = { 0x1.d466770cfb237p-2, 0x1.2b25476e416dap-1,
                         -0x1.30efca291a66ep-1,-0x1.9a644b62ac4e7p-1,
                          0x1.c7a76da161edap-1,-0x1.702a9ae94c280p-7,
                         -0x1.db997617a90dfp-1, 0x1.cfae4578f406ep-1 };
const num_t yosh8_k[] = { 0x1.d466770cfb237p-1, 0x1.03c82f9f0f6fbp-2,
                         -0x1.71e1d610de42dp+0,-0x1.4413aa8e705cep-3,
                          0x1.f029e2f32ff94p+0,-0x1.f5ea8d5ed529ep+0,
                          0x1.a5117472c1becp-4, 0x1.b55d2e31c7eafp+0 };

const struct {
  const ssz_t  n;
  const num_t *d;
  const num_t *k;
} yosh[] = {
  {yosh2_n, yosh2_d, yosh2_k},   // yosh2 -> 0..0, ord=2, j=0, n=1, k=-1
  {yosh4_n, yosh4_d, yosh4_k},   // yosh4 -> 0..1, ord=4, j=1, n=2, k=-3
  {yosh6_n, yosh6_d, yosh6_k},   // yosh6 -> 0..3, ord=6, j=2, n=4, k=-7
  {yosh8_n, yosh8_d, yosh8_k},   // yosh8 -> 0..7, ord=8, j=3, n=8, k=-15
};

void mad_trk_slice_dkd (mflw_t *m, num_t lw, trkfun *thick, trkfun *kick, int ord)
{
  ensure(ord >= 2 && ord <= 8, "invalid dkd/tkt order 2..8");
  int j = ord/2-1;
  int n = 1<<j;
  int k = -2*n;
  int d = m->rflw.sdir; // this is above polymorphic data, hence same for all

  FOR(i,n) {
    thick(m, lw*yosh[j].d[i  ], ++k*d);
     kick(m, lw*yosh[j].k[i  ], ++k*d);
  } thick(m, lw*yosh[j].d[--n], ++k*d);
  RFOR(i,n) {
     kick(m, lw*yosh[j].k[i  ], ++k*d);
    thick(m, lw*yosh[j].d[i  ], ++k*d);
  }
}

void mad_trk_slice_tkt (mflw_t *m, num_t lw, trkfun *thick, trkfun *kick, int n)
{
  mad_trk_slice_dkd(m, lw, thick, kick, n);
}

// --- track one Boole slice --------------------------------------------------o

const ssz_t boole2_n    = 1;
const num_t boole2_d    = 1.;
const num_t boole2_k[]  = {1./2};
const ssz_t boole4_n    = 2;
const num_t boole4_d    = 1./2;
const num_t boole4_k[]  = {1./6, 4./6};
const ssz_t boole6_n    = 3;
const num_t boole6_d    = 1./4;
const num_t boole6_k[]  = {7./90, 32./90, 12./90};
const ssz_t boole8_n    = 4;
const num_t boole8_d    = 1./6;
const num_t boole8_k[]  = {41./840, 216./840, 27./840, 272./840};
const ssz_t boole10_n   = 5;
const num_t boole10_d   = 1./8;
const num_t boole10_k[] = {  989./28350, 5888./28350, -928./28350, 10496./28350,
                           -4540./28350};
const ssz_t boole12_n   = 6;
const num_t boole12_d   = 1./10;
const num_t boole12_k[] = { 16067./598752,  106300./598752, -48525./598752,
                           272400./598752, -260550./598752, 427368./598752};

const struct {
  const ssz_t  n;
  const num_t  d;
  const num_t *k;
} boole[] = {
  {boole2_n , boole2_d , boole2_k }, // bool2  -> 0..0, ord=2,  j=0, n=0, k=-1
  {boole4_n , boole4_d , boole4_k }, // bool4  -> 0..1, ord=4,  j=1, n=1, k=-2
  {boole6_n , boole6_d , boole6_k }, // bool6  -> 0..2, ord=6,  j=2, n=2, k=-4
  {boole8_n , boole8_d , boole8_k }, // bool8  -> 0..3, ord=8,  j=3, n=3, k=-6
  {boole10_n, boole10_d, boole10_k}, // bool10 -> 0..4, ord=10, j=4, n=4, k=-8
  {boole12_n, boole12_d, boole12_k}, // bool12 -> 0..5, ord=12, j=5, n=5, k=-10
} ;

void mad_trk_slice_kmk (mflw_t *m, num_t lw, trkfun *thick, trkfun *kick, int ord)
{
  ensure(ord >= 2 && ord <= 12, "invalid kmk order 2..12");
  int j = ord/2-1;
  int n = j;
  int k = -2*n;                      if (!k) --k;
  int d = m->rflw.sdir; // this is above polymorphic data, hence same for all

  FOR(i,n) {
     kick(m, lw*boole[j].k[i], k++*d);
    thick(m, lw*boole[j].d   , k++*d);
  }  kick(m, lw*boole[j].k[n], k++*d); if (!n) ++n;
  RFOR(i,n) {
    thick(m, lw*boole[j].d   , k++*d);
     kick(m, lw*boole[j].k[i], k++*d);
  }
}

// --- track one Gauss-Legendre slice -----------------------------------------o

// coefficients of the Yoshida composition of Gauss-Legendre steps (glk_coef in
// madl_symint.mad): n kicks k[0..n-1] between the n+1 drifts d[0..n]

void mad_trk_slice_glk (mflw_t *m, num_t lw, trkfun *thick, trkfun *kick, int n,
                        const num_t *d, const num_t *k)
{
  int s = m->rflw.sdir; // this is above polymorphic data, hence same for all

  FOR(j,n) {
    thick(m, lw*d[j], (2*j-n  )*s);
     kick(m, lw*k[j], (2*j-n+1)*s);
  } thick(m, lw*d[n], n*s);
}

// --- track one Gauss-Lobatto slice ------------------------------------------o

// coefficients of the Gauss-Lobatto rules (lob_cf in madl_symint.mad): n kicks
// k[0..n-1] around the n-1 thick maps d[0..n-2]

void mad_trk_slice_lob (mflw_t *m, num_t lw, trkfun *thick, trkfun *kick, int n,
                        const num_t *d, const num_t *k)
{
  if (thick == mad_trk_quad_thick_r && (kick == mad_trk_quad_kick_r || kick == mad_trk_quad_kick__r)) {
    if (quad_slice_lob<par_t>(m->rflw, lw, n, d, k)) return;
  } else
  if (thick == mad_trk_quad_thick_t && (kick == mad_trk_quad_kick_t || kick == mad_trk_quad_kick__t)) {
    if (quad_slice_lob<map_t>(m->tflw, lw, n, d, k)) return;
  } else
  if (thick == mad_trk_quad_thick_p && (kick == mad_trk_quad_kick_p || kick == mad_trk_quad_kick__p)) {
    if (quad_slice_lob<prm_t>(m->pflw, lw, n, d, k)) return;
  }

  int s = m->rflw.sdir; // this is above polymorphic data, hence same for all

  FOR(j,n-1) {
     kick(m, lw*k[j], (2*j-n+1)*s);
    thick(m, lw*d[j], (2*j-n+2)*s);
  }  kick(m, lw*k[n-1], (n-1)*s);
}

// --- track one Teapot slice -------------------------------------------------o

const struct {
  const num_t d;
  const num_t D;
  const num_t k;
} teapot[] = {
  {1./6 , 4./6 , 1./2 }, // teapot2 -> 0..0, knd=2, j=0, n=1, k=-2
  {1./8 , 3./8 , 1./3 }, // teapot3 -> 0..1, knd=3, j=1, n=2, k=-3
  {3./30, 8./30, 1./4 }, // teapot4 -> 0..2, knd=4, j=2, n=3, k=-4
} ;

void mad_trk_slice_tpt (mflw_t *m, num_t lw, trkfun *thick, trkfun *kick, int knd)
{
  ensure(knd >= 2 && knd <= 4, "invalid teapot kind 2..4");
  int j = knd-2;
  int n = knd-1;
  int k = knd-1;
  int d = m->rflw.sdir; // this is above polymorphic data, hence same for all

    thick(m, lw*teapot[j].d, k++*d);
  FOR(i,n) {
     kick(m, lw*teapot[j].k, k++*d);
    thick(m, lw*teapot[j].D, k++*d);
  }  kick(m, lw*teapot[j].k, k++*d);
    thick(m, lw*teapot[j].d, k++*d);
}

// --- speed tests ------------------------------------------------------------o

#if TPSA_SPDTESTS
void mad_trk_spdtest (int n, int k)
{
  mad_desc_newv(6, 1);

  tpsa x ( "X"); x .set( 0   , 1);
  tpsa px("PX"); px.set( 1e-7, 2);
  tpsa y ( "Y"); y .set( 0   , 3);
  tpsa py("PY"); py.set(-1e-7, 4);
  tpsa t ( "T"); t .set( 0   , 5);
  tpsa pt("PT"); pt.set( 0   , 6);

  tpsa_t*   par[] = { x.ptr(), px.ptr(), y.ptr(), py.ptr(), t.ptr(), pt.ptr() };
  tpsa_t* *pars[] = {par};

  union cflw_x m = { .tflw = {
    .name="spdtest", .dbg=0,

    .el=1, .eld=1, .elc=0, .lrad=0,
    .eh=0, .ehd=0, .ang=0, .mang=0,

    .pc=1, .beta=1, .betgam=0, .charge=1, .echarge=1,

    .sdir=1, .edir=1, .pdir=0, .T=0, .Tbak=-1,

    .k1=0, .ks=0, .volt=0, .freq=0, .lag=0, .sa=0, .ca=1, .nbsl=0,

    .frng=0, .fmax=2, .e=0, .h=0, .a=0, .fint=0, .fsh=0, .hgap=0, .f1=0, .f2=0,

    .rot=false, .trn=false,
    .dx=0, .dy=0, .ds=0, .dthe=0, .dphi=0, .dpsi=0, .tlt=0,

    .nmul=1, .knl={1e-7}, .ksl={0},
    .snm=0,  .bfx={0}   , .bfy={0},

    .npar=1, .par=pars  ,// .map=maps,
  }};

  switch(k) {
//  case 0: {
//    FOR(i,n) mad_trk_strex_drift_r (&m, 1, 1);
//    par_t p(&m,0);
//    printf("x =% -.16e\npx=% -.16e\ny =% -.16e\npy=% -.16e\nt =% -.16e\npt=% -.16e\n",
//            p.x, p.px, p.y, p.py, p.t, p.pt);
//  } break;

  case 1: {
    FOR(i,n) mad_trk_strex_drift_t (&m, 1, 1);
    map_t p(m.tflw,0);
    stdout << p.x << p.px << p.y << p.py << p.t << p.pt;
  } break;

//  case 2: {
//    FOR(i,n) {
//      mad_trk_strex_drift_r (&m, 0.5, 1);
//      mad_trk_strex_kick_r  (&m,   1, 1);
//      mad_trk_strex_drift_r (&m, 0.5, 1);
//    }
//    par_t p(&m,0);
//    printf("x =% -.16e\npx=% -.16e\ny =% -.16e\npy=% -.16e\nt =% -.16e\npt=% -.16e\n",
//            p.x, p.px, p.y, p.py, p.t, p.pt);
//  } break;

  case 3: {
    FOR(i,n) {
      mad_trk_strex_drift_t (&m, 0.5, 1);
      mad_trk_strex_kick_t  (&m,   1, 1);
      mad_trk_strex_drift_t (&m, 0.5, 1);
    }
    map_t p(m.tflw,0);
    stdout << p.x << p.px << p.y << p.py << p.t << p.pt;
  } break;

//  case 4: {
//    FOR(i,n) mad_trk_slice_tkt(&m, 1, mad_trk_strex_drift_r, mad_trk_strex_kick_r, 2);
//    par_t p(&m,0);
//    printf("x =% -.16e\npx=% -.16e\ny =% -.16e\npy=% -.16e\nt =% -.16e\npt=% -.16e\n",
//            p.x, p.px, p.y, p.py, p.t, p.pt);
//  } break;

  case 5: {
    FOR(i,n) mad_trk_slice_tkt(&m, 1, mad_trk_strex_drift_t, mad_trk_strex_kick_t, 2);
    map_t p(m.tflw,0);
    stdout << p.x << p.px << p.y << p.py << p.t << p.pt;
  } break;
/*
  case 6: {
    FOR(i,n) mad_trk_slice_tkt(&m, 1, mad_trk_curex_drift_r, mad_trk_curex_kick_r, 2);
    par_t p(&m,0);
    printf("x =% -.16e\npx=% -.16e\ny =% -.16e\npy=% -.16e\nt =% -.16e\npt=% -.16e\n",
            p.x, p.px, p.y, p.py, p.t, p.pt);
  } break;

  case 7: {
    FOR(i,n) mad_trk_slice_tkt(&m, 1, mad_trk_curex_drift_t, mad_trk_curex_kick_t, 2);
    map_t p(&m,0);
    stdout << p.x << p.px << p.y << p.py << p.t << p.pt;
  } break;
*/
  default:
    printf("unknown use case %d\n", k);
  }
}
#endif // TPSA_SPDTESTS

/*
time: 0.001262 sec
local t=os.clock() MAD._C.mad_trk_spdtest(1e6,0) print(os.clock()-t, "sec")

time: 0.397203 sec
MAD._C.mad_mcollect()
local t=os.clock() MAD._C.mad_trk_spdtest(1e6,1) print(os.clock()-t, "sec")
MAD._C.mad_mdump(nil)

time: 0.005795 sec
do
local m = {el=1, eld=1, beam={beta=1}, T=0, atdebug=\->(), npar=1,
{x=0,px=1e-7,y=0,py=-1e-7,t=0,pt=0}}
local f =\n=> for i=1,n do MAD.dynmap.strex_drift(nil,m,1,1) end end
m[1].px, m[1].py = 1e-7, -1e-7
local t=os.clock() f(1e6) print(os.clock()-t, "sec")
MAD.utility.printf("x =% -.16e\npx=% -.16e\ny =% -.16e\npy=% -.16e\nt =% -.16e\npt=% -.16e\n",
m[1].x, m[1].px, m[1].y, m[1].py, m[1].t, m[1].pt)
end

time: 2.679041 sec
do
local m = {el=1, eld=1, beam={beta=1}, T=0, atdebug=\->(), npar=1, MAD.damap()}
m[1].px, m[1].py = 1e-7, -1e-7
local f =\n=> for i=1,n do MAD.dynmap.strex_drift(nil,m,1,1) end end
local t=os.clock() f(1e6) print(os.clock()-t, "sec")
m[1]:print()
end
*/

// --- unit tests -------------------------------------------------------------o

#if TPSA_CPPTESTS
#include "mad_ctpsa.hpp"

void mad_trk_cpptest (void)
{
  mad_desc_newv(6, 1);

#if TPSA_USE_TRC
#define TRC(...) printf(#__VA_ARGS__ "\n"); __VA_ARGS__
#else
#define TRC(...) __VA_ARGS__
#endif

// Real version
{ TRC(tpsa a("A");                             )
  TRC(tpsa_ref ar(a.ptr());                    )

  TRC( a   = 1.;                               )
  TRC( a  += 1.;                               )
  TRC( ar  = 1.;                               )
  TRC( ar += 1.;                               )

  TRC( a  = a;                                 )
  TRC( a += a;                                 )
  TRC( a  = ar;                                )
  TRC( a += ar;                                )
  TRC( a  = a+a;                               )
  TRC( a += a+a;                               )
  TRC( a  = 2*a;                               )
  TRC( a += 2*a;                               )
  TRC( a  = 1.;                                )
  TRC( a += 1.;                                )
  TRC( a  = tpsa();                            ) // tpsa(a);       // error
  TRC( a += tpsa();                            ) // tpsa(a);       // error
  TRC( a  = tpsa(a+a);                         )
  TRC( a += tpsa(a+a);                         )
  TRC( a  = tpsa_ref(a.ptr());                 ) // tpsa_ref(a);   // error
  TRC( a += tpsa_ref(a.ptr());                 ) // tpsa_ref(a+b); // error

  TRC( ar  = a;                                )
  TRC( ar += a;                                )
  TRC( ar  = ar;                               )
  TRC( ar += ar;                               )
  TRC( ar  = a+a;                              )
  TRC( ar += a+a;                              )
  TRC( ar  = 2*a;                              )
  TRC( ar += 2*a;                              )
  TRC( ar  = 1.;                               )
  TRC( ar += 1.;                               )
  TRC( ar  = tpsa();                           )  // tpsa(a);       // error
  TRC( ar += tpsa();                           )  // tpsa(a);       // error
  TRC( ar  = tpsa(a+a);                        )
  TRC( ar += tpsa(a+a);                        )
  TRC( ar  = tpsa_ref(a.ptr());                ) // tpsa_ref(a);   // error
  TRC( ar += tpsa_ref(a.ptr());                ) // tpsa_ref(a+b); // error

  TRC( tpsa()  = a;                            )
  TRC( tpsa() += a;                            )
  TRC( tpsa()  = ar;                           )
  TRC( tpsa() += ar;                           )
  TRC( tpsa()  = a+a;                          )
  TRC( tpsa() += a+a;                          )
  TRC( tpsa()  = 2*a;                          )
  TRC( tpsa() += 2*a;                          )
  TRC( tpsa()  = 1.;                           )
  TRC( tpsa() += 1.;                           )
  TRC( tpsa()  = tpsa();                       )  // tpsa(a); // error
  TRC( tpsa() += tpsa();                       )  // tpsa(a); // error
  TRC( tpsa()  = tpsa(a+a);                    )
  TRC( tpsa() += tpsa(a+a);                    )
  TRC( tpsa()  = tpsa_ref(a.ptr());            ) // tpsa_ref(a);   // error
  TRC( tpsa() += tpsa_ref(a.ptr());            ) // tpsa_ref(a+b); // error

  TRC( tpsa_ref(a.ptr())  = a;                 )
  TRC( tpsa_ref(a.ptr()) += a;                 )
  TRC( tpsa_ref(a.ptr())  = ar;                )
  TRC( tpsa_ref(a.ptr()) += ar;                )
  TRC( tpsa_ref(a.ptr())  = a+a;               )
  TRC( tpsa_ref(a.ptr()) += a+a;               )
  TRC( tpsa_ref(a.ptr())  = 2*a;               )
  TRC( tpsa_ref(a.ptr()) += 2*a;               )
  TRC( tpsa_ref(a.ptr())  = 1.;                )
  TRC( tpsa_ref(a.ptr()) += 1.;                )
  TRC( tpsa_ref(a.ptr())  = tpsa();            ) // tpsa(a);       // error
  TRC( tpsa_ref(a.ptr()) += tpsa();            ) // tpsa(a);       // error
  TRC( tpsa_ref(a.ptr())  = tpsa(a+a);         )
  TRC( tpsa_ref(a.ptr()) += tpsa(a+a);         )
  TRC( tpsa_ref(a.ptr())  = tpsa_ref(a.ptr()); ) // tpsa_ref(a);   // error
  TRC( tpsa_ref(a.ptr()) += tpsa_ref(a.ptr()); ) // tpsa_ref(a+b); // error

  TRC( const tpsa b {  a+1+a+2+a+3 };          )
  TRC( const tpsa c { (a+1)*sqr(a+2)+a*2 };    )

  TRC( const tpsa d =  a+1+a+2+a+2;            )
  TRC( const tpsa e = (a+1)*sqr(a+2)+a*2;      )

  TRC(       tpsa f =  a+1+a+2+a+2;            )
  TRC(       tpsa g = (a+1)*sqr(a+2)+a*2;      )
}

// Complex version
{ TRC(ctpsa a("A");                            )
  TRC(ctpsa_ref ar(a.ptr());                   )

  TRC( a   = 1.;                               )
  TRC( a  += 1.;                               )
  TRC( ar  = 1.;                               )
  TRC( ar += 1.;                               )

  TRC( a  = a;                                 )
  TRC( a += a;                                 )
  TRC( a  = ar;                                )
  TRC( a += ar;                                )
  TRC( a  = a+a;                               )
  TRC( a += a+a;                               )
  TRC( a  = 2*a;                               )
  TRC( a += 2*a;                               )
  TRC( a  = 1.;                                )
  TRC( a += 1.;                                )
  TRC( a  = ctpsa();                           ) // ctpsa(a);       // error
  TRC( a += ctpsa();                           ) // ctpsa(a);       // error
  TRC( a  = ctpsa(a+a);                        )
  TRC( a += ctpsa(a+a);                        )
  TRC( a  = ctpsa_ref(a.ptr());                ) // ctpsa_ref(a);   // error
  TRC( a += ctpsa_ref(a.ptr());                ) // ctpsa_ref(a+b); // error

  TRC( ar  = a;                                )
  TRC( ar += a;                                )
  TRC( ar  = ar;                               )
  TRC( ar += ar;                               )
  TRC( ar  = a+a;                              )
  TRC( ar += a+a;                              )
  TRC( ar  = 2*a;                              )
  TRC( ar += 2*a;                              )
  TRC( ar  = 1.;                               )
  TRC( ar += 1.;                               )
  TRC( ar  = ctpsa();                          )  // ctpsa(a);       // error
  TRC( ar += ctpsa();                          )  // ctpsa(a);       // error
  TRC( ar  = ctpsa(a+a);                       )
  TRC( ar += ctpsa(a+a);                       )
  TRC( ar  = ctpsa_ref(a.ptr());               ) // ctpsa_ref(a);   // error
  TRC( ar += ctpsa_ref(a.ptr());               ) // ctpsa_ref(a+b); // error

  TRC( ctpsa()  = a;                           )
  TRC( ctpsa() += a;                           )
  TRC( ctpsa()  = ar;                          )
  TRC( ctpsa() += ar;                          )
  TRC( ctpsa()  = a+a;                         )
  TRC( ctpsa() += a+a;                         )
  TRC( ctpsa()  = 2*a;                         )
  TRC( ctpsa() += 2*a;                         )
  TRC( ctpsa()  = 1.;                          )
  TRC( ctpsa() += 1.;                          )
  TRC( ctpsa()  = ctpsa();                     )  // ctpsa(a); // error
  TRC( ctpsa() += ctpsa();                     )  // ctpsa(a); // error
  TRC( ctpsa()  = ctpsa(a+a);                  )
  TRC( ctpsa() += ctpsa(a+a);                  )
  TRC( ctpsa()  = ctpsa_ref(a.ptr());          ) // ctpsa_ref(a);   // error
  TRC( ctpsa() += ctpsa_ref(a.ptr());          ) // ctpsa_ref(a+b); // error

  TRC( ctpsa_ref(a.ptr())  = a;                )
  TRC( ctpsa_ref(a.ptr()) += a;                )
  TRC( ctpsa_ref(a.ptr())  = ar;               )
  TRC( ctpsa_ref(a.ptr()) += ar;               )
  TRC( ctpsa_ref(a.ptr())  = a+a;              )
  TRC( ctpsa_ref(a.ptr()) += a+a;              )
  TRC( ctpsa_ref(a.ptr())  = 2*a;              )
  TRC( ctpsa_ref(a.ptr()) += 2*a;              )
  TRC( ctpsa_ref(a.ptr())  = 1.;               )
  TRC( ctpsa_ref(a.ptr()) += 1.;               )
  TRC( ctpsa_ref(a.ptr())  = ctpsa();          ) // ctpsa(a);       // error
  TRC( ctpsa_ref(a.ptr()) += ctpsa();          ) // ctpsa(a);       // error
  TRC( ctpsa_ref(a.ptr())  = ctpsa(a+a);       )
  TRC( ctpsa_ref(a.ptr()) += ctpsa(a+a);       )
  TRC( ctpsa_ref(a.ptr())  = ctpsa_ref(a.ptr());) // ctpsa_ref(a);   // error
  TRC( ctpsa_ref(a.ptr()) += ctpsa_ref(a.ptr());) // ctpsa_ref(a+b); // error

  TRC( const ctpsa b {  a+1+a+2+a+3 };         )
  TRC( const ctpsa c { (a+1)*sqr(a+2)+a*2 };   )

  TRC( const ctpsa d =  a+1+a+2+a+2;           )
  TRC( const ctpsa e = (a+1)*sqr(a+2)+a*2;     )

  TRC(       ctpsa f =  a+1+a+2+a+2;           )
  TRC(       ctpsa g = (a+1)*sqr(a+2)+a*2;     )
}

// Real <-> Complex conversion
{ TRC( tpsa a("A");                            )
  TRC( tpsa_ref ar(a.ptr());                   )
  TRC( tpsa b("B");                            )
  TRC( tpsa_ref br(b.ptr());                   )

  TRC(ctpsa c(a);                              )
  TRC(ctpsa_ref cr(c.ptr());                   )
  TRC(ctpsa d(a,b);                            )
  TRC(ctpsa_ref dr(d.ptr());                   )

  c = a;
  c = ar;
  a = real(d);
  b = imag(d);
  a = real(dr);
  b = imag(dr);
}
}
#endif // TPSA_CPPTESTS
