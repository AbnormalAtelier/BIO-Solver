/* C99 postprocessor for this structured, rectangular flat-plate VTK mesh.
   No solver rerun and no change to the original accuracy checker. */
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double x, y0, y1, u;
} Cell;
typedef struct {
    double y0, y1, u;
} Row;
typedef struct {
    double eta, velocity;
} Reference;

static void findToken(FILE *f, const char *target) {
    char word[64];
    while (fscanf(f, "%63s", word) == 1)
        if (!strcmp(word, target))
            return;
    fprintf(stderr, "missing VTK token: %s\n", target);
    exit(1);
}

static Cell *readFlow(const char *path, int *count) {
    FILE *f = fopen(path, "r");
    if (!f) {
        perror(path);
        exit(1);
    }
    int np, nc, total;
    char kind[64], name[64];
    findToken(f, "POINTS");
    assert(fscanf(f, "%d %63s", &np, kind) == 2 && np > 0);
    double *px = malloc((size_t)np * sizeof(double)), *py = malloc((size_t)np * sizeof(double));
    assert(px && py);
    for (int i = 0; i < np; ++i) {
        double z;
        assert(fscanf(f, "%lf %lf %lf", &px[i], &py[i], &z) == 3);
    }
    findToken(f, "CELLS");
    assert(fscanf(f, "%d %d", &nc, &total) == 2 && nc > 0);
    Cell *cells = calloc((size_t)nc, sizeof *cells);
    assert(cells);
    for (int i = 0; i < nc; ++i) {
        int nv;
        assert(fscanf(f, "%d", &nv) == 1 && nv == 4);
        double x0 = DBL_MAX, x1 = -DBL_MAX, y0 = DBL_MAX, y1 = -DBL_MAX;
        for (int j = 0; j < nv; ++j) {
            int id;
            assert(fscanf(f, "%d", &id) == 1 && id >= 0 && id < np);
            x0 = fmin(x0, px[id]);
            x1 = fmax(x1, px[id]);
            y0 = fmin(y0, py[id]);
            y1 = fmax(y1, py[id]);
        }
        cells[i].x = 0.5 * (x0 + x1);
        cells[i].y0 = y0;
        cells[i].y1 = y1;
    }
    free(px);
    free(py);
    findToken(f, "CELL_DATA");
    assert(fscanf(f, "%d", &total) == 1 && total == nc);
    findToken(f, "VECTORS");
    assert(fscanf(f, "%63s %63s", name, kind) == 2 && !strcmp(name, "U"));
    for (int i = 0; i < nc; ++i) {
        double v, w;
        assert(fscanf(f, "%lf %lf %lf", &cells[i].u, &v, &w) == 3);
        assert(isfinite(cells[i].u));
    }
    fclose(f);
    *count = nc;
    return cells;
}

static int compareRows(const void *a, const void *b) {
    const Row *ra = a, *rb = b;
    return (ra->y0 > rb->y0) - (ra->y0 < rb->y0);
}

static int column(const Cell *cells, int count, double x, Row *rows) {
    int n = 0;
    for (int i = 0; i < count; ++i)
        if (fabs(cells[i].x - x) < 1e-10)
            rows[n++] = (Row){cells[i].y0, cells[i].y1, cells[i].u};
    qsort(rows, (size_t)n, sizeof *rows, compareRows);
    return n;
}

static double velocityAt(const Row *rows, int n, double y) {
    double previousY = 0, previousU = 0; /* no-slip wall */
    for (int i = 0; i < n; ++i) {
        double cy = 0.5 * (rows[i].y0 + rows[i].y1);
        if (y <= cy) {
            double w = (y - previousY) / (cy - previousY);
            return previousU + w * (rows[i].u - previousU);
        }
        previousY = cy;
        previousU = rows[i].u;
    }
    return rows[n - 1].u;
}

static double deficit(const Row *rows, int n, double edge, double height) {
    double result = 0;
    for (int i = 0; i < n; ++i) {
        double width = fmax(0, fmin(height, rows[i].y1) - rows[i].y0);
        result += width * (1 - rows[i].u / edge);
    }
    return result;
}

int main(int argc, char **argv) {
    if (argc != 5) {
        fprintf(stderr, "usage: %s nasa-blasius.dat Re_L method result.vtk\n", argv[0]);
        return 2;
    }
    Reference reference[64];
    int nr = 0;
    FILE *f = fopen(argv[1], "r");
    assert(f);
    char line[256];
    while (fgets(line, sizeof line, f)) {
        double eta, unused, velocity;
        if (sscanf(line, "%lf %lf %lf", &eta, &unused, &velocity) == 3) {
            assert(nr < 64);
            reference[nr++] = (Reference){eta, velocity};
        }
    }
    fclose(f);
    assert(nr == 41 && reference[0].eta == 0);
    /* Independent check of table transcription and the sqrt(2) convention:
       integrating 1-f' must recover the standard displacement coefficient. */
    double firstIntegral = 0, secondIntegral = 0;
    for (int i = 0; i < nr; ++i) {
        double expectedEta = i <= 20 ? 0.1 * i : 2 + 0.2 * (i - 20);
        assert(fabs(reference[i].eta - expectedEta) < 1e-12);
        if (i <= 20)
            firstIntegral += (i == 0 || i == 20 ? 1 : (i % 2 ? 4 : 2)) * (1 - reference[i].velocity);
        if (i >= 20)
            secondIntegral += (i == 20 || i == 40 ? 1 : (i % 2 ? 4 : 2)) * (1 - reference[i].velocity);
    }
    double coefficient = sqrt(2) * (0.1 * firstIntegral + 0.2 * secondIntegral) / 3;
    assert(fabs(coefficient - 1.7208) < 3e-5);
    const double reynolds = strtod(argv[2], NULL), nu = 0.001, length = 12;
    assert(reynolds > 0);
    double uinf = reynolds * nu / length;
    int count;
    Cell *cells = readFlow(argv[4], &count);
    Row *rows = malloc((size_t)count * sizeof *rows), *right = malloc((size_t)count * sizeof *right);
    assert(rows && right);
    const double positions[] = {3, 6, 10};
    for (int station = 0; station < 3; ++station) {
        double x = positions[station], xl = -DBL_MAX, xr = DBL_MAX;
        for (int i = 0; i < count; ++i) {
            if (cells[i].x <= x)
                xl = fmax(xl, cells[i].x);
            if (cells[i].x >= x)
                xr = fmin(xr, cells[i].x);
        }
        assert(xl > -DBL_MAX && xr < DBL_MAX);
        int n = column(cells, count, xl, rows), m = column(cells, count, xr, right);
        assert(n > 1 && n == m && fabs(rows[0].y0) < 1e-12);
        double w = xr > xl ? (x - xl) / (xr - xl) : 0;
        for (int i = 0; i < n; ++i) {
            assert(fabs(rows[i].y0 - right[i].y0) < 1e-10);
            assert(fabs(rows[i].y1 - right[i].y1) < 1e-10);
            rows[i].u += w * (right[i].u - rows[i].u);
        }
        double rex = uinf * x / nu;
        double cf = 2 * nu * rows[0].u / (0.5 * (rows[0].y0 + rows[0].y1) * uinf * uinf);
        double cfReference = 0.664 / sqrt(rex);
        double maxError = 0, sumSquares = 0;
        int samples = 0;
        double scale = sqrt(2 * nu * x / uinf), height = rows[n - 1].y1;
        for (int i = 0; i < nr && reference[i].eta <= 4; ++i) {
            double y = reference[i].eta * scale;
            assert(y <= height);
            double error = velocityAt(rows, n, y) / uinf - reference[i].velocity;
            maxError = fmax(maxError, fabs(error));
            sumSquares += error * error;
            ++samples;
        }
        double topVelocity = rows[n - 1].u, cut = 4 * scale;
        double dstar = deficit(rows, n, topVelocity, height);
        double cutDstar = deficit(rows, n, topVelocity, cut);
        double dstarReference = 1.7208 * sqrt(nu * x / uinf);
        double localVelocity = velocityAt(rows, n, cut);
        double localDstar = deficit(rows, n, localVelocity, cut);
        printf("%.0f,%s,%.0f,%.12g,%.12g,%.12g,%.9g,%.9g,%.9g,%.12g,%.12g,%.9g,%.12g,%.12g,%.12g,%.9g,%.9g\n",
               reynolds, argv[3], x, uinf, cf, cfReference,
               100 * fabs(cf / cfReference - 1), 100 * maxError, 100 * sqrt(sumSquares / samples),
               dstar, dstarReference, 100 * fabs(dstar / dstarReference - 1),
               cutDstar, dstar - cutDstar, localDstar, topVelocity / uinf, localVelocity / uinf);
    }
    free(cells);
    free(rows);
    free(right);
    return 0;
}
