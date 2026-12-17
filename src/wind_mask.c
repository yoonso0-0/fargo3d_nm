#include "fargo3d.h"

/* Central wind source for the bhlcyl setup (-DWIND_MASK).

   Cells whose centre lies at spherical radius r = sqrt(R^2+z^2) <
   WINDRADIUS take the steady constant-speed wind state

     rho = WINDDENSITY (WINDRADIUS/r)^2,   v = WINDSPEED r_hat,
     c   = WINDSPEED/WINDMACH (adiabatic, c^2 = GAMMA P/rho).

   Every face of a masked cell gets the radial wind velocity evaluated
   at the face centre, so all flow out of the mask is prescribed.
   boundaries() calls this after the physical boundaries, which happens
   after every ghost fill, before the pressure work, and after transport
   (REAPPLY_PHYSICAL_BC), on every patch of every level. */

#ifdef WIND_MASK

#if !defined(CYLINDRICAL) || defined(X) || !defined(Y) || !defined(Z)
#error "WIND_MASK needs a CYLINDRICAL build with -DY -DZ and no X dimension"
#endif

void WindMask() {
  if (Fluidtype != GAS) return;

  INPUT(Density);
  INPUT(Energy);
  INPUT(Vy);
  INPUT(Vz);
  OUTPUT(Density);
  OUTPUT(Energy);
  OUTPUT(Vy);
  OUTPUT(Vz);

  real *density = Density->field_cpu;
  real *energy = Energy->field_cpu;
  real *vy = Vy->field_cpu;
  real *vz = Vz->field_cpu;
  int size_y = Ny+2*NGHY;
  int size_z = Nz+2*NGHZ;
  int i = 0, j, k;

  real r_w2 = WINDRADIUS*WINDRADIUS;
  real c_w = WINDSPEED/WINDMACH;
  // Internal energy per unit mass: e/rho = c^2/(GAMMA (GAMMA-1)).
  real e_per_rho = c_w*c_w/(GAMMA*(GAMMA-1.0));

  for (k = 0; k < size_z; k++) {
    for (j = 0; j < size_y; j++) {
      real R = ymed(j), z = zmed(k);
      real r2 = R*R + z*z;
      int inside = (r2 < r_w2);
      // Lower neighbours share the faces stored at index (j,k).
      int inside_ym = (j > 0) && (ymed(j-1)*ymed(j-1) + z*z < r_w2);
      int inside_zm = (k > 0) && (R*R + zmed(k-1)*zmed(k-1) < r_w2);
      if (inside) {
        density[l] = WINDDENSITY*r_w2/r2;
        energy[l] = density[l]*e_per_rho;
      }
      if (inside || inside_ym) {
        real r = sqrt(ymin(j)*ymin(j) + z*z);
        vy[l] = (r > 0.0 ? WINDSPEED*ymin(j)/r : 0.0);
      }
      if (inside || inside_zm) {
        real r = sqrt(R*R + zmin(k)*zmin(k));
        vz[l] = (r > 0.0 ? WINDSPEED*zmin(k)/r : 0.0);
      }
    }
  }
}

#endif
