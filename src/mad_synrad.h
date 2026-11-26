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

// damping kick of the damap i (0-based) over the half slice aelw [m] at a slice
// boundary with pole face e (tan) and side es (+1 entry, -1 exit, 0 none).
// el  : length of the multipoles strengths (knl/el is the field)
// eh  : curvature of the reference, bsol: solenoid strength (ks*edir)
// crad: 2/3 r gamma^3 (classical radius r of the beam particle)
// out : scalar parts before the kick of dp1, h2, npx, npy, npz, hlw (see below)
//       and of dp1 after the kick (h2 = 0: no radiation, others not set)
enum { mad_srad_dp1, mad_srad_ndp1, mad_srad_h2 , mad_srad_npx,
       mad_srad_npy, mad_srad_npz , mad_srad_hlw, mad_srad_nout };

void mad_trk_srad_damp_t (mflw_t *m, int i, num_t aelw, num_t el, num_t e,
                          num_t es, num_t eh, num_t bsol, num_t crad, num_t out[]);
void mad_trk_srad_damp_p (mflw_t *m, int i, num_t aelw, num_t el, num_t e,
                          num_t es, num_t eh, num_t bsol, num_t crad, num_t out[]);

// --- end --------------------------------------------------------------------o

#endif // MAD_SYNRAD_H
