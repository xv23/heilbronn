/* Simulated annealing for the Heilbronn problem in the unit square.
 *
 * The energy is the sum over all triangles of (1 / area^4)^(2^level). As the level
 * rises, the smallest triangles dominate and the energy approaches a pure max-min
 * objective. Points can be moved in symmetric orbits.
 *
 * Build: cc -O3 -ffast-math -march=native -shared -fPIC anneal.c -o anneal.so -lm
 */
#include <math.h>
#include <stdint.h>
#include <string.h>

#define MAXN 104
enum { NONE, ROT2, ROT4, DIAGONAL, VERTICAL };

static uint64_t next(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static double uni(uint64_t *s) { return (next(s) >> 11) * 0x1.0p-53; }

/* energy of the triangles containing point i but none of the points [skip, i) */
static double point_energy(const float *x, const float *y, int n, int i, int skip, float scale, int level) {
    float u[MAXN], v[MAXN];
    int m = 0;
    for (int j = 0; j < n; j++)
        if (j < skip || j > i) { u[m] = (x[j] - x[i]) * scale; v[m] = y[j] - y[i]; m++; }
    double total = 0;
    for (int a = 1; a < m; a++) {
        float ua = u[a], va = v[a], sum = 0;
        for (int b = 0; b < a; b++) {
            float d = ua * v[b] - u[b] * va;
            float w = 1.0f / (d * d + 1e-3f);
            w *= w;
            if (level > 0) w *= w;
            if (level > 1) w *= w;
            sum += w;
        }
        total += sum;
    }
    return total;
}

static double orbit_energy(const float *x, const float *y, int n, int first, int size, float scale, int level) {
    double e = 0;
    for (int i = first; i < first + size; i++) e += point_energy(x, y, n, i, first, scale, level);
    return e;
}

static double total_energy(const float *x, const float *y, int n, float scale, int level) {
    double e = 0;
    for (int i = 0; i < n; i++) e += point_energy(x, y, n, i, 0, scale, level);
    return e;
}

static void images(int sym, int size, double px, double py, float *x, float *y) {
    x[0] = px; y[0] = py;
    if (size == 1) return;
    if (sym == ROT2) { x[1] = 1 - px; y[1] = 1 - py; }
    if (sym == ROT4) { x[1] = 1 - py; y[1] = px; x[2] = 1 - px; y[2] = 1 - py; x[3] = py; y[3] = 1 - px; }
    if (sym == DIAGONAL) { x[1] = py; y[1] = px; }
    if (sym == VERTICAL) { x[1] = 1 - px; y[1] = py; }
}

static double reflect(double v) {
    if (v < 0) v = -v;
    if (v > 1) v = 2 - v;
    return v < 0 ? 0 : v > 1 ? 1 : v;
}

/* `axis` points lie on the mirror line. `fresh` = 0 starts from the points in out. */
double anneal(int n, int sym, int axis, long moves, uint64_t seed, double area, double hot, int fresh, double *out) {
    uint64_t s = seed;
    float x[MAXN], y[MAXN], bx[4], by[4];
    int first[MAXN], size[MAXN], orbits = 0, full = sym == NONE ? 1 : sym == ROT4 ? 4 : 2;
    for (int i = 0; i < n; orbits++) {
        first[orbits] = i;
        size[orbits] = i < axis ? 1 : full;
        double px = fresh ? uni(&s) : out[2 * i], py = fresh ? uni(&s) : out[2 * i + 1];
        if (i < axis) { if (sym == DIAGONAL) py = px; else px = 0.5; }
        images(sym, size[orbits], px, py, x + i, y + i);
        i += size[orbits];
    }
    float scale = 1 / (2 * area);
    int level = -1;
    double e = 0, step = fresh ? 0.3 : 0.05;
    long tried = 0, taken = 0;
    for (long k = 0; k < moves; k++) {
        double t = (double)k / moves;
        int want = t < 0.3 ? 0 : t < 0.65 ? 1 : 2;
        if (want != level || k % 100000 == 0) { level = want; e = total_energy(x, y, n, scale, level); }
        double temp = hot * pow(1e-3, t);
        int o = next(&s) % orbits, f = first[o], z = size[o];
        double before = orbit_energy(x, y, n, f, z, scale, level);
        memcpy(bx, x + f, z * sizeof(float));
        memcpy(by, y + f, z * sizeof(float));
        double px, py;
        if (uni(&s) < 0.03) { px = uni(&s); py = uni(&s); }
        else {
            px = reflect(x[f] + step * (2 * uni(&s) - 1));
            py = reflect(y[f] + step * (2 * uni(&s) - 1));
        }
        if (f < axis) { if (sym == DIAGONAL) py = px; else px = 0.5; }
        images(sym, z, px, py, x + f, y + f);
        double after = e - before + orbit_energy(x, y, n, f, z, scale, level);
        tried++;
        if (after <= e || uni(&s) < pow(e / after, 1 / temp)) { e = after; taken++; }
        else { memcpy(x + f, bx, z * sizeof(float)); memcpy(y + f, by, z * sizeof(float)); }
        if (tried == 500) {
            step *= taken > 150 ? 1.15 : 0.87;
            if (step > 0.5) step = 0.5;
            if (step < 1e-4) step = 1e-4;
            tried = taken = 0;
        }
    }
    for (int i = 0; i < n; i++) { out[2 * i] = x[i]; out[2 * i + 1] = y[i]; }
    double least = 1;
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) for (int k = 0; k < j; k++) {
        double d = fabs((out[2*j]-out[2*i])*(out[2*k+1]-out[2*i+1]) - (out[2*k]-out[2*i])*(out[2*j+1]-out[2*i+1])) / 2;
        if (d < least) least = d;
    }
    return least;
}
