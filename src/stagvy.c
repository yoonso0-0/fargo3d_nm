#include "fargo3d.h"

/* Staggered transport of the Y velocity in the Y sweep (-DSTAGGERED_VY).

   The stock scheme moves vy as two half momenta per cell (Mmy = rho
   vy(j), Mpy = rho vy(j+1)), each advected as a cell-centred density,
   then rebuilds vy(j) from the density-weighted mean of the two halves
   that meet at face j. In effect the momentum flux through the centre
   of cell j is the arithmetic mean of the mass fluxes through faces j
   and j+1 times vy there. Next to a cylindrical axis the mass flux
   grows like R^2, so that mean is twice the true flux at the centre of
   the axis cell, which drains too much R momentum from the first faces.

   Here the Y sweep updates vy on its own control volumes: the volume of
   face j runs from the centre of cell j-1 to the centre of cell j.

   - Each cell's mass is split between its two halves by their volumes.
   - The mass flux through the centre of cell j is the one that keeps
     both halves at those fractions: Fc = a F(j) + b F(j+1), with a, b
     the fractions of the cell volume in its upper and lower half.
   - The momentum flux through that centre is Fc times the upwind,
     slope-limited, time-centred vy there.
   - The momentum of the face volume includes the first moment of the
     limited linear vy profile, so P = M vy + s D with
     D = int rho (y - y_face) dV. This makes a linear vy field advect
     exactly in any geometry (D = rho dy^3/12 next to the axis). The
     slope in the new momentum is the new one, so the conversion back
     to vy is iterated NSTAGITER times (the D term is a few per cent
     of M vy at most, so each pass gains about that factor).

   The faces' new velocities are then written back into Mmy/Mpy using
   the swept densities, so the final NewVelocity_y returns them as they
   are. The staggered solve updates the radial faces from one patch edge
   to the other. It holds the outer ghost faces at Vy_temp so the slope
   iteration cannot spread invalid ghost momenta into the active mesh.
   The axis face is set by the BC.

   The Z sweep (which runs before this one) still advects Mmy/Mpy as in
   the stock code, and the velocity before this sweep is rebuilt from
   them with the stock density weights. Volume weights look more
   consistent but are not: the nested-mesh correction of the Z fluxes of
   Mmy/Mpy sums fine half momenta that sit at shifted R positions, and
   only the equal-weight rebuild cancels that shift. With volume weights
   vR on the first face below a fine patch came out 2x wrong and a
   3-level run blew up at t ~ 10.

   Limits: CPU only, builds without X. The Y fluxes of vy momentum are
   not corrected at coarse/fine Y edges of nested patches (the stock
   code corrects its half-momentum fluxes there); mass and momentum
   here use the face fluxes before that correction. */

#ifdef STAGGERED_VY

#ifdef GPU
#error "STAGGERED_VY is CPU only"
#endif
#ifdef X
#error "STAGGERED_VY is written for builds without X"
#endif

#ifndef NSTAGITER
#define NSTAGITER 3
#endif

static real *buf = NULL;
static long bufsize = 0;

/* Radial measure of [a,b] (volume per unit of the other coordinates)
   and its first moment about y0. */
static real meas(real a, real b) {
#if defined(CYLINDRICAL)
  return 0.5*(b*b - a*a);
#elif defined(SPHERICAL)
  return (b*b*b - a*a*a)/3.0;
#else
  return b - a;
#endif
}
static real mom1(real a, real b, real y0) {
#if defined(CYLINDRICAL)
  return (b*b*b - a*a*a)/3.0 - y0*0.5*(b*b - a*a);
#elif defined(SPHERICAL)
  return (b*b*b*b - a*a*a*a)/4.0 - y0*(b*b*b - a*a*a)/3.0;
#else
  return 0.5*(b*b - a*a) - y0*(b - a);
#endif
}

static real limited(real dm, real dp) {
  if (dm*dp <= 0.0) return 0.0;
  return 2.0*dm*dp/(dm + dp);
}

/* Before TransportY(Density): Density holds the pre-sweep densities,
   DensStar the face densities. Computes the new face velocities into
   buf. */
void StaggeredVy_a(real dt) {
  INPUT(Density);
  INPUT(DensStar);
  INPUT(Vy_temp);
  INPUT(Mpy);
  INPUT(Mmy);
  real *rho = Density->field_cpu;
  real *rs = DensStar->field_cpu;
  real *vt = Vy_temp->field_cpu;
  real *mpy = Mpy->field_cpu;
  real *mmy = Mmy->field_cpu;
  int ny = Ny+2*NGHY, nz = Nz+2*NGHZ;
  int first_face = NGHY, last_face = NGHY+Ny;
  long pitch = Pitch_cpu, stride = Stride_cpu;
  long need = stride*nz + 16;
  if (need > bufsize) {
    buf = (real *)realloc(buf, need*sizeof(real));
    bufsize = need;
  }
  real *vnew = buf;

  real vf[ny], sl[ny], Fm[ny], Gm[ny], rn[ny];
  real vn[ny], sn[ny], Pn[ny], Mn[ny], Dn[ny];
  int upd[ny];
  for (int k = 0; k < nz; k++) {
    long row = k*stride;
    /* Rebuild active face velocities from the Z-swept half momenta. */
    for (int j = 0; j < ny; j++) {
      long l0 = row + j*pitch;
      if (j < first_face || j > last_face) {
        vf[j] = vt[l0];
      } else {
        long lm = l0 - pitch;
        real m = rho[lm] + rho[l0];
        vf[j] = (m != 0.0) ? (mpy[lm] + mmy[l0])/m : 0.0;
      }
      vn[j] = vf[j];
      sl[j] = 0.0;
    }
    for (int j = first_face; j <= last_face; j++) {
      sl[j] = limited((vf[j]-vf[j-1])/(ymin(j)-ymin(j-1)),
                      (vf[j+1]-vf[j])/(ymin(j+1)-ymin(j)));
    }
    /* Each boundary face needs the fluxes of both adjacent cells. */
    for (int j = first_face-1; j <= last_face+1; j++) {
      long l0 = row + j*pitch;
      Fm[j] = vt[l0]*rs[l0]*SurfY(j,k)*dt;
    }
    /* Momentum through each cell centre and density after the sweep. */
    for (int j = first_face-1; j <= last_face; j++) {
      long l0 = row + j*pitch;
      real hL = meas(ymin(j), ymed(j)), hR = meas(ymed(j), ymin(j+1));
      real a = hR/(hL+hR), b = hL/(hL+hR);
      real mass = a*Fm[j] + b*Fm[j+1];
      real uc = 0.5*(vf[j] + vf[j+1]);
      real xd = ymed(j) - 0.5*uc*dt;
      int up = (mass > 0.0) ? j : j+1;
      real vs = vf[up] + sl[up]*(xd - ymin(up));
      Gm[j] = mass*vs;
      rn[j] = rho[l0] - (Fm[j+1] - Fm[j])*InvVol(j,k);
    }
    /* New face momentum P, mass Mn and first-moment weight Dn. */
    for (int j = first_face; j <= last_face; j++) {
      long l0 = row + j*pitch;
      upd[j] = 0;
      if (ymin(j) <= 0.0) continue;  /* axis face (and below): set by the BC */
      long lm = l0 - pitch;
      real fac_m = Vol(j-1,k)/meas(ymin(j-1), ymin(j));
      real fac_0 = Vol(j,k)/meas(ymin(j), ymin(j+1));
      real wm = fac_m*meas(ymed(j-1), ymin(j));
      real w0 = fac_0*meas(ymin(j), ymed(j));
      real dm = fac_m*mom1(ymed(j-1), ymin(j), ymin(j));
      real d0 = fac_0*mom1(ymin(j), ymed(j), ymin(j));
      real M = wm*rho[lm] + w0*rho[l0];
      real D = dm*rho[lm] + d0*rho[l0];
      Pn[j] = M*vf[j] + sl[j]*D - (Gm[j] - Gm[j-1]);
      Mn[j] = wm*rn[j-1] + w0*rn[j];
      Dn[j] = dm*rn[j-1] + d0*rn[j];
      if (Mn[j] > 0.0) {
        upd[j] = 1;
        vn[j] = (Pn[j] - sl[j]*Dn[j])/Mn[j];
      }
    }
    /* The slope in P = M v + s D is the new one: iterate. */
    for (int it = 0; it < NSTAGITER; it++) {
      for (int j = first_face; j <= last_face; j++)
        sn[j] = limited((vn[j]-vn[j-1])/(ymin(j)-ymin(j-1)),
                        (vn[j+1]-vn[j])/(ymin(j+1)-ymin(j)));
      for (int j = first_face; j <= last_face; j++)
        if (upd[j]) vn[j] = (Pn[j] - sn[j]*Dn[j])/Mn[j];
    }
    for (int j = 0; j < ny; j++) vnew[row + j*pitch] = vn[j];
  }
}

/* After TransportY(Density): store the new face velocities as half
   momenta with the swept densities. */
void StaggeredVy_b(void) {
  INPUT(Density);
  INPUT(Mpy);
  INPUT(Mmy);
  OUTPUT(Mpy);
  OUTPUT(Mmy);
  real *rho = Density->field_cpu;
  real *mpy = Mpy->field_cpu;
  real *mmy = Mmy->field_cpu;
  int ny = Ny+2*NGHY, nz = Nz+2*NGHZ;
  long pitch = Pitch_cpu, stride = Stride_cpu;
  real *vnew = buf;
  for (int k = 0; k < nz; k++) {
    for (int j = 0; j < ny; j++) {
      long l0 = k*stride + j*pitch;
      mmy[l0] = rho[l0]*vnew[l0];
      if (j < ny-1) mpy[l0] = rho[l0]*vnew[l0+pitch];
    }
  }
}

#endif
