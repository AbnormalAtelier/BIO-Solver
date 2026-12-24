#ifndef WALL_DISTANCE_H
#define WALL_DISTANCE_H

#include "../../io/case.h"

#ifdef __cplusplus
extern "C" {
#endif
/* Host setup for a checked mesh and resolved flow BCs.
   Fill nCells distances to the closest PATCH_WALL line segment, including endpoints.
   Return 1 on success; otherwise diagnose the error and return 0.
   This initial implementation costs O(nCells * nWallFaces). */
int computeWallDistance(const Mesh *m, const FlowBCs *bc, double *distance);
#ifdef __cplusplus
}
#endif

#endif
