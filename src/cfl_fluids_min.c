#include "fargo3d.h"

// Local to the current patch. Reduce across ranks only after all patches.
real CflFluidsMin(void) {
  int i;
  real step = INFINITY;
  for (i=0; i<NFluids_per_rank; i++) {
    // Propagate invalid limits to the collective null-step check.
    if (!(Min[i] > 0.0)) return 0.0;
    if (step > Min[i])
      step = Min[i];
  }
  return step;
}
