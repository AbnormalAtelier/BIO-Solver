#define _DEFAULT_SOURCE /* mkstemps */
#include "mesh.h"

#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static void fatal(const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "error: ");
    vfprintf(stderr, fmt, ap);
    fprintf(stderr, "\n");
    va_end(ap);
    exit(1);
}

typedef struct {
    uint64_t key;
    int idx;
} Rec; /* idx = cell-face entry or patch id */

static uint64_t edgeKey(int a, int b) {
    if (a > b) {
        int t = a;
        a = b;
        b = t;
    }
    return ((uint64_t)(uint32_t)a << 32) | (uint32_t)b;
}
static int cmpRec(const void *a, const void *b) {
    uint64_t ka = ((const Rec *)a)->key, kb = ((const Rec *)b)->key;
    return (ka > kb) - (ka < kb);
}

typedef struct {
    int type, phys, n[4];
} Elem;
typedef struct {
    int tag;
    char name[NAME_LEN];
} PhysName;

#define GETLINE()                                                                                                      \
    do {                                                                                                               \
        if (!fgets(line, sizeof line, f))                                                                              \
            fatal("unexpected end of mesh file");                                                                      \
    } while (0)

static int findPatch(Mesh *m, const char *name) {
    for (int p = 0; p < m->nPatches; ++p)
        if (strcmp(m->patchNames[p], name) == 0)
            return p;
    if (m->nPatches == MAX_PATCH)
        fatal("too many boundary patches (max %d)", MAX_PATCH);
    snprintf(m->patchNames[m->nPatches], NAME_LEN, "%s", name);
    return m->nPatches++;
}

static void readGmsh22(const char *path, Mesh *m) {
    FILE *f = fopen(path, "r");
    if (!f)
        fatal("cannot open mesh file: %s", path);
    memset(m, 0, sizeof *m);

    char line[1024];
    PhysName *pn = NULL;
    int nPn = 0;
    int *nodeIndex = NULL;
    int maxId = 0;
    Elem *el = NULL;
    int nEl = 0;

    while (fgets(line, sizeof line, f)) {
        if (!strncmp(line, "$MeshFormat", 11)) {
            double ver;
            int bin, sz;
            if (fscanf(f, "%lf %d %d", &ver, &bin, &sz) != 3 || (int)ver != 2 || bin != 0)
                fatal("only Gmsh ASCII format 2.x is supported; use: gmsh -2 -format msh2 file.geo");
        } else if (!strncmp(line, "$PhysicalNames", 14)) {
            GETLINE();
            nPn = atoi(line);
            pn = malloc(nPn * sizeof *pn);
            for (int i = 0; i < nPn; ++i) {
                int dim = 0, tag = 0;
                char name[NAME_LEN] = "";
                GETLINE();
                sscanf(line, "%d %d \"%63[^\"]\"", &dim, &tag, name);
                pn[i].tag = (dim == 1) ? tag : -1;
                strcpy(pn[i].name, name);
            }
        } else if (!strncmp(line, "$Nodes", 6)) {
            if (fscanf(f, "%d", &m->nNodes) != 1)
                fatal("bad $Nodes section");
            m->px = malloc(m->nNodes * sizeof(double));
            m->py = malloc(m->nNodes * sizeof(double));
            int *ids = malloc(m->nNodes * sizeof(int));
            for (int i = 0; i < m->nNodes; ++i) {
                double z;
                if (fscanf(f, "%d %lf %lf %lf", &ids[i], &m->px[i], &m->py[i], &z) != 4)
                    fatal("bad node line");
                if (ids[i] > maxId)
                    maxId = ids[i];
            }
            nodeIndex = malloc((maxId + 1) * sizeof(int));
            for (int i = 0; i <= maxId; ++i)
                nodeIndex[i] = -1;
            for (int i = 0; i < m->nNodes; ++i)
                nodeIndex[ids[i]] = i;
            free(ids);
        } else if (!strncmp(line, "$Elements", 9)) {
            GETLINE();
            int n = atoi(line);
            el = malloc(n * sizeof *el);
            for (int i = 0; i < n; ++i) {
                GETLINE();
                int id, type, ntags, pos = 0, used;
                if (sscanf(line, "%d %d %d%n", &id, &type, &ntags, &used) != 3)
                    fatal("bad element line");
                pos = used;
                int phys = 0;
                for (int t = 0; t < ntags; ++t) {
                    int tag;
                    sscanf(line + pos, "%d%n", &tag, &used);
                    pos += used;
                    if (t == 0)
                        phys = tag;
                }
                int nn = type == 1 ? 2 : type == 2 ? 3 : type == 3 ? 4 : 0;
                if (!nn)
                    continue; /* points, 3D, higher order: ignored */
                Elem *e = &el[nEl++];
                e->type = type;
                e->phys = phys;
                for (int k = 0; k < nn; ++k) {
                    int g;
                    sscanf(line + pos, "%d%n", &g, &used);
                    pos += used;
                    if (g > maxId || nodeIndex[g] < 0)
                        fatal("element references unknown node %d", g);
                    e->n[k] = nodeIndex[g];
                }
            }
        }
    }
    fclose(f);
    if (!m->nNodes)
        fatal("no nodes found in %s", path);

    /* ---- cells (CCW) ---- */
    int nCells = 0, nEntries = 0;
    for (int i = 0; i < nEl; ++i)
        if (el[i].type != 1) {
            ++nCells;
            nEntries += el[i].type == 2 ? 3 : 4;
        }
    if (!nCells)
        fatal("no 2D cells found. Define a Physical Surface in the .geo file, otherwise Gmsh does not write cells");
    m->nCells = nCells;
    m->cellOff = malloc((nCells + 1) * sizeof(int));
    m->cellNodes = malloc(nEntries * sizeof(int));
    int c = 0, k = 0;
    m->cellOff[0] = 0;
    for (int i = 0; i < nEl; ++i) {
        if (el[i].type == 1)
            continue;
        int nn = el[i].type == 2 ? 3 : 4;
        double a = 0;
        for (int j = 0; j < nn; ++j) {
            int p = el[i].n[j], q = el[i].n[(j + 1) % nn];
            a += m->px[p] * m->py[q] - m->px[q] * m->py[p];
        }
        for (int j = 0; j < nn; ++j)
            m->cellNodes[k + j] = a < 0 ? el[i].n[nn - 1 - j] : el[i].n[j];
        k += nn;
        m->cellOff[++c] = k;
    }

    m->cx = malloc(nCells * sizeof(double));
    m->cy = malloc(nCells * sizeof(double));
    m->vol = malloc(nCells * sizeof(double));
    for (c = 0; c < nCells; ++c) {
        int s = m->cellOff[c], n = m->cellOff[c + 1] - s;
        double A = 0, Cx = 0, Cy = 0;
        for (int i = 0; i < n; ++i) {
            int p = m->cellNodes[s + i], q = m->cellNodes[s + (i + 1) % n];
            double cr = m->px[p] * m->py[q] - m->px[q] * m->py[p];
            A += cr;
            Cx += (m->px[p] + m->px[q]) * cr;
            Cy += (m->py[p] + m->py[q]) * cr;
        }
        A *= 0.5;
        m->vol[c] = A;
        m->cx[c] = Cx / (6 * A);
        m->cy[c] = Cy / (6 * A);
    }

    /* ---- pair up cell edges by sorting on the edge key ---- */
    m->off = m->cellOff;
    int *cellOf = malloc(nEntries * sizeof(int));
    Rec *rec = malloc(nEntries * sizeof(Rec));
    m->nbr = malloc(nEntries * sizeof(int));
    m->patch = malloc(nEntries * sizeof(int));
    m->Sx = malloc(nEntries * sizeof(double));
    m->Sy = malloc(nEntries * sizeof(double));
    m->fx = malloc(nEntries * sizeof(double));
    m->fy = malloc(nEntries * sizeof(double));
    for (c = 0; c < nCells; ++c) {
        int s = m->cellOff[c], n = m->cellOff[c + 1] - s;
        for (int i = 0; i < n; ++i) {
            int p = m->cellNodes[s + i], q = m->cellNodes[s + (i + 1) % n], e = s + i;
            cellOf[e] = c;
            rec[e].key = edgeKey(p, q);
            rec[e].idx = e;
            m->nbr[e] = -1;
            m->patch[e] = -2;
            double dx = m->px[q] - m->px[p], dy = m->py[q] - m->py[p];
            m->Sx[e] = dy;
            m->Sy[e] = -dx; /* outward for a CCW cell */
            m->fx[e] = 0.5 * (m->px[p] + m->px[q]);
            m->fy[e] = 0.5 * (m->py[p] + m->py[q]);
        }
    }
    qsort(rec, nEntries, sizeof(Rec), cmpRec);
    for (int i = 0; i < nEntries;) {
        int j = i + 1;
        while (j < nEntries && rec[j].key == rec[i].key)
            ++j;
        if (j - i > 2)
            fatal("non-manifold edge in mesh");
        if (j - i == 2) {
            int a = rec[i].idx, b = rec[i + 1].idx;
            m->nbr[a] = cellOf[b];
            m->nbr[b] = cellOf[a];
            m->patch[a] = m->patch[b] = -1;
        }
        i = j;
    }

    /* ---- boundary patches from line elements ---- */
    int nLines = 0;
    for (int i = 0; i < nEl; ++i)
        nLines += el[i].type == 1;
    Rec *lr = malloc((nLines + 1) * sizeof(Rec));
    int nl = 0;
    for (int i = 0; i < nEl; ++i) {
        if (el[i].type != 1)
            continue;
        char name[NAME_LEN];
        snprintf(name, sizeof name, "physical_%d", el[i].phys);
        for (int t = 0; t < nPn; ++t)
            if (pn[t].tag == el[i].phys)
                strcpy(name, pn[t].name);
        lr[nl].key = edgeKey(el[i].n[0], el[i].n[1]);
        lr[nl].idx = findPatch(m, name);
        ++nl;
    }
    qsort(lr, nl, sizeof(Rec), cmpRec);
    int unassigned = 0;
    for (c = 0; c < nCells; ++c) {
        int s = m->cellOff[c], n = m->cellOff[c + 1] - s;
        for (int i = 0; i < n; ++i) {
            int e = s + i;
            if (m->nbr[e] >= 0)
                continue;
            Rec key = {edgeKey(m->cellNodes[s + i], m->cellNodes[s + (i + 1) % n]), 0};
            Rec *hit = bsearch(&key, lr, nl, sizeof(Rec), cmpRec);
            if (!hit) {
                ++unassigned;
                continue;
            }
            m->patch[e] = hit->idx;
            m->patchFaceCount[hit->idx]++;
        }
    }
    if (unassigned)
        fatal("%d boundary faces have no Physical Curve; every boundary curve must be in a Physical Curve", unassigned);

    free(lr);
    free(rec);
    free(cellOf);
    free(el);
    free(pn);
    free(nodeIndex);
}

void checkMesh(const Mesh *m) {
    const double PI = 3.14159265358979323846;
    double xmin = 1e300, xmax = -1e300, ymin = 1e300, ymax = -1e300;
    for (int i = 0; i < m->nNodes; ++i) {
        if (m->px[i] < xmin)
            xmin = m->px[i];
        if (m->px[i] > xmax)
            xmax = m->px[i];
        if (m->py[i] < ymin)
            ymin = m->py[i];
        if (m->py[i] > ymax)
            ymax = m->py[i];
    }
    double tiny = 1e-14 * (xmax - xmin) * (ymax - ymin); /* "no area" relative to the domain size */

    int badVol = 0, badFace = 0, badGrad = 0, firstVol = -1, firstFace = -1, firstGrad = -1, nInt = 0;
    double maxAngle = 0, sumAngle = 0;
    for (int c = 0; c < m->nCells; ++c) {
        if (!(m->vol[c] > tiny)) {
            if (!badVol++)
                firstVol = c;
            continue;
        }
        double axx = 0, axy = 0, ayy = 0;
        for (int e = m->off[c]; e < m->off[c + 1]; ++e) {
            int n = m->nbr[e];
            /* interior: cell centre -> neighbour centre; boundary: cell centre -> face centre */
            double dx = (n >= 0 ? m->cx[n] : m->fx[e]) - m->cx[c], dy = (n >= 0 ? m->cy[n] : m->fy[e]) - m->cy[c];
            double S = hypot(m->Sx[e], m->Sy[e]), d = hypot(dx, dy), Sd = m->Sx[e] * dx + m->Sy[e] * dy;
            if (!(Sd > 0) || !(S > 0)) {
                if (!badFace++)
                    firstFace = c;
                continue;
            }
            if (n >= 0) {
                double cosA = Sd / (S * d), angle = acos(cosA > 1 ? 1 : cosA) * 180 / PI;
                if (angle > maxAngle)
                    maxAngle = angle;
                sumAngle += angle;
                ++nInt;
            }
            double w = 1.0 / (d * d);
            axx += w * dx * dx;
            axy += w * dx * dy;
            ayy += w * dy * dy;
        }
        /* the weighted directions are unit vectors, so det is 0 for collinear neighbours and about (faces/2)^2 otherwise */
        if (!(axx * ayy - axy * axy > 1e-10)) {
            if (!badGrad++)
                firstGrad = c;
        }
    }
    if (badVol)
        fatal("mesh: %d cells have zero or negative area (first: cell %d at %g, %g)", badVol, firstVol, m->cx[firstVol],
              m->cy[firstVol]);
    if (badFace)
        fatal("mesh: %d faces point away from their neighbour (S.d <= 0), the cells are inverted or badly distorted "
              "(first: cell %d at %g, %g)",
              badFace, firstFace, m->cx[firstFace], m->cy[firstFace]);
    if (badGrad)
        fatal("mesh: %d cells have collinear neighbours, the gradient cannot be computed (first: cell %d at %g, %g)",
              badGrad, firstGrad, m->cx[firstGrad], m->cy[firstGrad]);

    printf("mesh quality: non-orthogonality max %.1f deg, mean %.1f deg\n", maxAngle, nInt ? sumAngle / nInt : 0.0);
    if (maxAngle > 70)
        fprintf(stderr,
                "warning: mesh non-orthogonality reaches %.1f deg (> 70); the deferred correction converges "
                "slowly on such meshes, use many nonOrthCorrectors or a nonOrthTolerance\n",
                maxAngle);
}

/* 1 if the file is already Gmsh ASCII format 2.x, 0 otherwise (4.x, binary, or not a Gmsh file at all). */
static int isGmsh22Ascii(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f)
        fatal("cannot open mesh file: %s", path);
    char line[1024];
    int ok = 0;
    while (fgets(line, sizeof line, f)) {
        if (!strncmp(line, "$MeshFormat", 11)) {
            double ver;
            int bin, sz;
            ok = fscanf(f, "%lf %d %d", &ver, &bin, &sz) == 3 && (int)ver == 2 && bin == 0;
            break;
        }
    }
    fclose(f);
    return ok;
}

/* Read any mesh Gmsh can open. Anything that is not 2.x ASCII is first converted with the gmsh
   executable ("gmsh in -0 -format msh2 -o tmp.msh") into a temporary file, which is read and deleted. */
void readGmsh(const char *path, Mesh *m) {
    if (isGmsh22Ascii(path)) {
        readGmsh22(path, m);
        return;
    }

    char tmp[] = "/tmp/fvm_mesh_XXXXXX.msh"; /* gmsh picks the format from the extension */
    int fd = mkstemps(tmp, 4);
    if (fd < 0)
        fatal("cannot create a temporary file for mesh conversion");
    close(fd);

    char q[1024];
    size_t n = 0; /* shell-quote the input path */
    q[n++] = '\'';
    for (const char *p = path; *p && n + 5 < sizeof q; ++p) {
        if (*p == '\'') {
            memcpy(q + n, "'\\''", 4);
            n += 4;
        } else
            q[n++] = *p;
    }
    q[n++] = '\'';
    q[n] = 0;

    char cmd[2048];
    snprintf(cmd, sizeof cmd, "gmsh %s -0 -format msh2 -o %s > /dev/null 2>&1", q, tmp);
    fprintf(stderr, "note: %s is not Gmsh 2.2 ASCII; converting with gmsh\n", path);
    if (system(cmd) != 0) {
        unlink(tmp);
        fatal("conversion with gmsh failed (is gmsh installed and on PATH? is %s a mesh Gmsh can read?)", path);
    }
    readGmsh22(tmp, m);
    unlink(tmp);
}

void freeMesh(Mesh *m) {
    free(m->px);
    free(m->py);
    free(m->cellOff);
    free(m->cellNodes);
    free(m->cx);
    free(m->cy);
    free(m->vol);
    free(m->nbr);
    free(m->patch);
    free(m->Sx);
    free(m->Sy);
    free(m->fx);
    free(m->fy);
    memset(m, 0, sizeof *m);
}
