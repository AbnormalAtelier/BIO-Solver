#include "vtk.h"
#include <stdio.h>
#include <stdlib.h>

/* opens the file and writes the grid, up to and including the CELL_DATA line */
static FILE *openGrid(const char *path, const Mesh *m) {
    FILE *f = fopen(path, "w");
    if (!f) {
        fprintf(stderr, "error: cannot write %s\n", path);
        exit(1);
    }
    fprintf(f, "# vtk DataFile Version 3.0\nfvm result\nASCII\nDATASET UNSTRUCTURED_GRID\n");
    fprintf(f, "POINTS %d double\n", m->nNodes);
    for (int i = 0; i < m->nNodes; ++i)
        fprintf(f, "%.16g %.16g 0\n", m->px[i], m->py[i]);
    fprintf(f, "CELLS %d %d\n", m->nCells, m->nCells + m->cellOff[m->nCells]);
    for (int c = 0; c < m->nCells; ++c) {
        fprintf(f, "%d", m->cellOff[c + 1] - m->cellOff[c]);
        for (int k = m->cellOff[c]; k < m->cellOff[c + 1]; ++k)
            fprintf(f, " %d", m->cellNodes[k]);
        fprintf(f, "\n");
    }
    fprintf(f, "CELL_TYPES %d\n", m->nCells);
    for (int c = 0; c < m->nCells; ++c)
        fprintf(f, "%d\n", m->cellOff[c + 1] - m->cellOff[c] == 3 ? 5 : 9);
    fprintf(f, "CELL_DATA %d\n", m->nCells);
    return f;
}

void writeVTK(const char *path, const Mesh *m, const double *phi, const double *gx, const double *gy) {
    FILE *f = openGrid(path, m);
    fprintf(f, "SCALARS phi double 1\nLOOKUP_TABLE default\n");
    for (int c = 0; c < m->nCells; ++c)
        fprintf(f, "%.16g\n", phi[c]);
    fprintf(f, "VECTORS grad_phi double\n");
    for (int c = 0; c < m->nCells; ++c)
        fprintf(f, "%.16g %.16g 0\n", gx[c], gy[c]);
    fclose(f);
}

void writeVTKFlow(const char *path, const Mesh *m, const double *u, const double *v, const double *p) {
    FILE *f = openGrid(path, m);
    fprintf(f, "SCALARS p double 1\nLOOKUP_TABLE default\n");
    for (int c = 0; c < m->nCells; ++c)
        fprintf(f, "%.16g\n", p[c]);
    fprintf(f, "VECTORS U double\n");
    for (int c = 0; c < m->nCells; ++c)
        fprintf(f, "%.16g %.16g 0\n", u[c], v[c]);
    fclose(f);
}
