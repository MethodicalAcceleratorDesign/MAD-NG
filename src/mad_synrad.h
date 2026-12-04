#ifndef MAD_SYNRAD_H
#define MAD_SYNRAD_H

/*
 o-----------------------------------------------------------------------------o
 |
 | C interface to synchrotron radiation maps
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
  - Provide interface to synchrotron radiation maps in C (see madl_synrad.mad).

 o-----------------------------------------------------------------------------o
 */

#include "mad_dynmap.h"

// --- interface --------------------------------------------------------------o

// damping kick of the damaps at the slice boundary is (0..nsl) of a step of
// weight lw (standard interface of the maps, see mad_dynmap.h), attributes of
// the flow m (parameters in 'p'): lrad, el, eld (straight bend), eh, mang, pdir,
// ks, the multipoles, and the radiation attributes set by the Lua:
// e1, e2: pole faces, nsl: number of slices, crad: 2/3 r gamma^3 (classical
// radius r of the beam particle), srad: npar x mad_srad_nout outputs or NULL,
// the scalar parts before the kick of dp1, h2, npx, npy, npz, hlw and of dp1
// after the kick (h2 = 0: no radiation, others not set). sd is the signed
// side of the corrected slice (+1 before, -1 after), or 0 without correction.
enum { mad_srad_dp1, mad_srad_ndp1, mad_srad_h2 , mad_srad_npx,
       mad_srad_npy, mad_srad_npz , mad_srad_hlw, mad_srad_nout };

void mad_trk_srad_damp_t (mflw_t *m, num_t lw, int is, int sd);
void mad_trk_srad_damp_p (mflw_t *m, num_t lw, int is, int sd);

// The kick also captures x, pt and the row-major 6x6 linear map at its
// input, for each damap with a nonzero field. No snapshot is used at h2=0.
enum { mad_srad_x0 = 36, mad_srad_pt0, mad_srad_nsnapshot };

void mad_trk_srad_snapshot_t (mflw_t *m, num_t lw, int is, int sd, num_t a[]);
void mad_trk_srad_snapshot_p (mflw_t *m, num_t lw, int is, int sd, num_t a[]);

// Accumulate the three modal invariants for one half slice. The modal map
// a is 6x6 row-major. sl is the signed square of the half length divided
// by three. On false, out is unchanged and the caller uses Van Loan.
log_t mad_srad_emit (const num_t a[], num_t h, num_t hs, num_t ez,
                    num_t px, num_t py, num_t pz, num_t dx, num_t dy,
                    num_t kq, num_t var, num_t hlw, num_t sl, num_t out[]);

// --- end --------------------------------------------------------------------o

#endif // MAD_SYNRAD_H
