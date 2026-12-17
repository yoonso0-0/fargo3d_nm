#ifndef VANLEER_Y_H
#define VANLEER_Y_H

#if defined(CYLINDRICAL) && !defined(X)
#ifdef __GPU
__device__
#endif
static inline real CylindricalCentroid(real left, real right) {
  // Centroid with weight |R| in a cell or swept interval on one side
  // of the axis. Negative radii are mirror ghost coordinates.
  real sum = left + right;
  real width = right - left;
  return sum == 0.0 ? 0.0 : 0.5 * sum + width * width / (6.0 * sum);
}
#endif

#endif
