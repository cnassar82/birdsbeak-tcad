/* The block LU (math/block_lu.c): right solutions, and a refusal in place of a wrong one.  The caller then takes
 * UMFPACK, so a matrix or right side that is not finite must never come back as solved. */
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "block_lu.h"

#define NX 9
#define NY 8
#define NV (NX * NY)
#define NB 3
#define N (NV * NB)
#define ACCURACY 1e-11
static int xadj[NV + 1], adj[6 * NV];
static double b[N], x[N];

static double noise(void) { return rand() / (double)RAND_MAX - 0.5; }

/* a triangulated NX x NY grid */
static void make_graph(void)
{
    static const int step[6][2] = { {-1,-1}, {0,-1}, {-1,0}, {1,0}, {0,1}, {1,1} };	/* neighbours in rising order */
    int i, k, n = 0;
    for (i = 0; i < NV; i++) {
	xadj[i] = n;
	for (k = 0; k < 6; k++) {
	    int c = i % NX + step[k][0], r = i / NX + step[k][1];
	    if (c >= 0 && c < NX && r >= 0 && r < NY) adj[n++] = r * NX + c;
	}
    }
    xadj[NV] = n;
}

/* a diffusion-like matrix; unlike: the fields differ in size as concentrations and a potential do */
static void fill(struct blu *lu, int unlike)
{
    double size[NB] = { 1.0, 1.0, 1.0 };
    double *d = blu_diag(lu), *e = blu_edge(lu);
    int i, r, c;
    if (unlike) { size[1] = 1e-18; size[2] = 1e6; }
    for (i = 0; i < NV; i++) for (r = 0; r < NB; r++) for (c = 0; c < NB; c++)
	*d++ = ((r == c ? 8.0 : 0.0) + noise()) * size[c];
    for (i = 0; i < xadj[NV]; i++) for (r = 0; r < NB; r++) for (c = 0; c < NB; c++)
	*e++ = ((r == c ? -1.0 : 0.0) + 0.3 * noise()) * size[c];
}

/* largest |b - A x| / (|A||x| + |b|) */
static double backward_error(struct blu *lu)
{
    const double *d = blu_diag(lu), *e = blu_edge(lu);
    double worst = 0.0;
    int i, k, r, c;
    for (i = 0; i < NV; i++) for (r = 0; r < NB; r++) {
	long double q = b[i * NB + r], sum = fabsl(q);
	for (c = 0; c < NB; c++) { long double z = (long double)d[(i * NB + r) * NB + c] * x[i * NB + c]; q -= z; sum += fabsl(z); }
	for (k = xadj[i]; k < xadj[i + 1]; k++) for (c = 0; c < NB; c++) {
	    long double z = (long double)e[(k * NB + r) * NB + c] * x[adj[k] * NB + c];
	    q -= z; sum += fabsl(z);
	}
	if (sum > 0 && !(fabsl(q) / sum <= worst)) worst = fabsl(q) / sum;
    }
    return worst;
}

int main(void)
{
    static const double bad[] = { NAN, INFINITY, -INFINITY };
    static const double scale[] = { 1.0, 1.0, 1e-300, 1e-309, 1e290 };	/* 1e-309: 1 / it is not finite */
    struct blu *lu;
    int i, k, t;
    make_graph();
    lu = blu_analyze(NV, NB, xadj, adj);
    assert(lu);

    for (t = 0; t < 5; t++) {
	fill(lu, t == 0);
	for (i = 0; i < N; i++) b[i] = (1.0 + noise()) * scale[t];
	assert(!blu_factor(lu));
	assert(blu_solve(lu, b, x, ACCURACY, BLU_MOST));
	assert(backward_error(lu) <= 1.01 * ACCURACY);
    }

    /* the factor of slightly different entries still serves */
    for (i = 0; i < N; i++) b[i] = 1.0 + noise();
    for (i = 0; i < N * NB; i++) blu_diag(lu)[i] *= 1.0 + 0.02 * noise();
    assert(blu_solve(lu, b, x, ACCURACY, BLU_MOST) > 1);
    assert(backward_error(lu) <= 1.01 * ACCURACY);

    /* one entry that is not finite, anywhere in the matrix: no factor */
    for (t = 0; t < 3; t++) {
	fill(lu, 1);
	for (i = 0; i < N * NB; i++) {
	    double *q = blu_diag(lu) + i, keep = *q;
	    *q = bad[t]; assert(blu_factor(lu)); *q = keep;
	}
	for (i = 0; i < xadj[NV] * NB * NB; i++) {
	    double *q = blu_edge(lu) + i, keep = *q;
	    *q = bad[t]; assert(blu_factor(lu)); *q = keep;
	}
	/* a whole column of them: it must not count as a field without a pivot */
	for (i = 0; i < NV; i++) for (k = 0; k < NB; k++) blu_diag(lu)[(i * NB + k) * NB + 1] = bad[t];
	for (i = 0; i < xadj[NV]; i++) for (k = 0; k < NB; k++) blu_edge(lu)[(i * NB + k) * NB + 1] = bad[t];
	assert(blu_factor(lu));
    }
    /* in the right side, or in the entries that come after the factor: not solved */
    fill(lu, 1);
    assert(!blu_factor(lu));
    for (t = 0; t < 3; t++) for (i = 0; i < N; i += 7) {
	double keep = b[i];
	b[i] = bad[t]; assert(!blu_solve(lu, b, x, ACCURACY, BLU_MOST)); b[i] = keep;
	keep = blu_diag(lu)[i];
	blu_diag(lu)[i] = bad[t]; assert(!blu_solve(lu, b, x, ACCURACY, BLU_MOST)); blu_diag(lu)[i] = keep;
    }

    /* a field that nothing enters or leaves (oxidant under nitride) is fixed up to a constant: its change is zero */
    blu_clear(lu);
    for (i = 0; i < NV; i++) for (k = 0; k < NB; k++) {
	blu_diag(lu)[(i * NB + k) * NB + k] = xadj[i + 1] - xadj[i] + (k == 1 ? 0 : 1);
	b[i * NB + k] = k == 1 ? 0.0 : 1.0 + noise();
    }
    for (i = 0; i < xadj[NV]; i++) for (k = 0; k < NB; k++) blu_edge(lu)[(i * NB + k) * NB + k] = -1.0;
    assert(!blu_factor(lu));
    assert(blu_solve(lu, b, x, ACCURACY, BLU_MOST));
    for (i = 0; i < NV; i++) assert(x[i * NB + 1] == 0.0);
    assert(backward_error(lu) <= 1.01 * ACCURACY);
    blu_free(lu);

    /* sizes it cannot hold */
    assert(!blu_analyze(0, NB, xadj, adj));
    assert(!blu_analyze(NV, 0, xadj, adj));
    assert(!blu_analyze(NV, BLU_MAX_NB + 1, xadj, adj));
    puts("PASS: block LU solves to its accuracy and refuses values that are not finite");
    return 0;
}
