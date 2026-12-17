//<FLAGS>
//#define __GPU
//#define __NOPROTO
//<\FLAGS>

//<INCLUDES>
#include "fargo3d.h"
#include "vanleer_y.h"
//<\INCLUDES>

void VanLeerY_a_cpu(Field *Q){
  
//<USER_DEFINED>
  INPUT(Q);
  OUTPUT(Slope);
//<\USER_DEFINED>

//<EXTERNAL>
  real* q = Q->field_cpu;
  real* slope = Slope->field_cpu;
  int pitch  = Pitch_cpu;
  int stride = Stride_cpu;
  int size_x = Nx+2*NGHX;
  int size_y = Ny+2*NGHY-1;
  int size_z = Nz+2*NGHZ;
//<\EXTERNAL>

//<INTERNAL>
  int i;
  int j;
  int k;
  real dqm;
  real dqp;
  int ll;
  int llym;
  int llyp;
//<\INTERNAL>

//<CONSTANT>
// real ymin(Ny+2*NGHY+1);
//<\CONSTANT>


//<MAIN_LOOP>

  i = j = k = 0;

#ifdef Z
  for (k=0; k<size_z; k++) {
#endif
#ifdef Y
    for (j=1; j<size_y; j++) {
#endif
#ifdef X
      for (i=0; i<size_x; i++) {
#endif
//<#>
	ll = l;
	llym = lym;
	llyp = lyp;

#if defined(CYLINDRICAL) && !defined(X)
	real left = ymin(j);
	real right = ymin(j+1);
	real center = CylindricalCentroid(left, right);
	real dist_m = center - CylindricalCentroid(ymin(j-1), left);
	real dist_p = CylindricalCentroid(right, ymin(j+2)) - center;
	dqm = (q[ll]-q[llym])/dist_m;
	dqp = (q[llyp]-q[ll])/dist_p;
#else
	dqm = (q[ll]-q[llym])/zone_size_y(j,k);
	dqp = (q[llyp]-q[ll])/zone_size_y(j+1,k);
#endif
	if(dqp*dqm<=0) slope[ll] = 0;
#ifndef DONOR
#if defined(CYLINDRICAL) && !defined(X)
	else {
	  // Mignone (2014), Eq. (37), written without dividing by a slope.
	  real c_m = dist_m / (center - left);
	  real c_p = dist_p / (right - center);
	  real scale = fmax(fabs(dqm), fabs(dqp));
	  real dm = dqm / scale;
	  real dp = dqp / scale;
	  slope[ll] = scale * (dm*dp * (c_p*dm + c_m*dp) /
	    (dm*dm + (c_p+c_m-2.0)*dm*dp + dp*dp));
	}
#else
	else  slope[ll] = 2.*dqp*dqm/(dqm+dqp);
#endif
#else
	else  slope[ll] = 0.0;
#endif
//<\#>
#ifdef X
      }
#endif
#ifdef Y
    }
#endif
#ifdef Z
  }
#endif
//<\MAIN_LOOP>
}
