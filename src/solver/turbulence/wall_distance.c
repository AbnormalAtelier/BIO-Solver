#include "wall_distance.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct {
    double ax, ay, tx, ty, length;
} WallSegment;

int computeWallDistance(const Mesh *m, const FlowBCs *bc, double *distance) {
    if (!m || !bc || !distance || m->nCells <= 0) {
        fprintf(stderr, "error: wall distance requires a checked mesh and resolved flow BCs\n");
        return 0;
    }

    int nWall = 0;
    for (int e = 0; e < m->off[m->nCells]; ++e)
        if (m->nbr[e] < 0 && m->patch[e] >= 0 && bc->kind[m->patch[e]] == PATCH_WALL)
            ++nWall;
    if (!nWall) {
        fprintf(stderr, "error: SA wall distance requires at least one no-slip wall face\n");
        return 0;
    }
    WallSegment *walls = malloc((size_t)nWall * sizeof *walls);
    if (!walls) {
        fprintf(stderr, "error: out of memory computing wall distance\n");
        return 0;
    }

    int w = 0;
    for (int cell = 0; cell < m->nCells; ++cell) {
        int start = m->cellOff[cell], n = m->cellOff[cell + 1] - start;
        for (int e = m->off[cell]; e < m->off[cell + 1]; ++e) {
            int patch = m->patch[e];
            if (m->nbr[e] >= 0 || patch < 0 || bc->kind[patch] != PATCH_WALL)
                continue;
            int side = e - m->off[cell];
            int a = m->cellNodes[start + side], b = m->cellNodes[start + (side + 1) % n];
            double dx = m->px[b] - m->px[a], dy = m->py[b] - m->py[a];
            double length = hypot(dx, dy);
            if (!(length > 0) || !isfinite(length) || !isfinite(m->px[a]) || !isfinite(m->py[a])) {
                fprintf(stderr, "error: invalid wall segment in cell %d\n", cell);
                free(walls);
                return 0;
            }
            walls[w++] = (WallSegment){m->px[a], m->py[a], dx / length, dy / length, length};
        }
    }

    for (int cell = 0; cell < m->nCells; ++cell) {
        if (!isfinite(m->cx[cell]) || !isfinite(m->cy[cell])) {
            fprintf(stderr, "error: non-finite cell centre in wall distance (cell %d)\n", cell);
            free(walls);
            return 0;
        }
        double nearest = INFINITY;
        for (int i = 0; i < nWall; ++i) {
            double dx = m->cx[cell] - walls[i].ax, dy = m->cy[cell] - walls[i].ay;
            double projection = dx * walls[i].tx + dy * walls[i].ty;
            projection = fmin(fmax(projection, 0.0), walls[i].length);
            double d = hypot(dx - projection * walls[i].tx, dy - projection * walls[i].ty);
            nearest = fmin(nearest, d);
        }
        if (!(nearest > 0) || !isfinite(nearest)) {
            fprintf(stderr, "error: invalid wall distance in cell %d\n", cell);
            free(walls);
            return 0;
        }
        distance[cell] = nearest;
    }
    free(walls);
    return 1;
}
