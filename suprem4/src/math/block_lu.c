/*   block_lu.c   (2026-12-28)
 *
 * Sparse LU for the coupled diffusion equations.  The matrix has one dense block (fields x fields) per node and per
 * mesh edge, and its block pattern is symmetric.  UMFPACK orders and pivots the scalar matrix and found small dense
 * blocks only (1.6 - 2.9 GFlop/s).  Here:
 *   - the nodes keep the caller's order (AMD fill-reducing, diffuse/prepare.c); supernodes are found once per mesh
 *     and merged where that costs few extra entries;
 *   - multifrontal factorization with dense kernels made for fronts of 20 - 300 unknowns (block_lu_kernels.h);
 *   - rows and columns are equilibrated, and rows are exchanged inside a supernode's pivot block only.  This is less
 *     general than UMFPACK's pivoting; the caller falls back to UMFPACK when the accuracy below is not reached;
 *   - an unknown without a pivot is left as it is.  A field without any exchange (an oxidant under a nitride mask) is
 *     determined up to a constant only: this is its solution with the smallest change;
 *   - the factor is only the preconditioner of a short GMRES iteration on the double precision matrix, which goes on
 *     until the componentwise backward error is at the asked level.  So it may be the factor of an earlier Newton
 *     iteration (blu_solve with new entries), at the same accuracy of the solution.
 * The result does not depend on the BLAS library. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "block_lu.h"

/* A factor in single precision was measured on recorded systems (2026-12-28): the factorization of a 2D system takes
 * 0.7 of the time, but a solution then needs 3 substitutions instead of 1: 18 % less in 2D, more in 1D.  Not used. */
typedef double real;
/* Four numbers per vector with AVX2, two without: the kernels keep 16 vectors in use, which is all SSE2 has (four per
 * vector took 7 times as long there, longer than UMFPACK). */
typedef real vec4 __attribute__((vector_size(32), aligned(8), may_alias));
typedef real vec2 __attribute__((vector_size(16), aligned(8), may_alias));
#define BLU_TINY 1e-13
#define LOADU(p) (*(const vec *)(p))
#define STOREU(p, v) (*(vec *)(p) = (v))

#if defined(__GNUC__) && !defined(__clang__)
#define BLU_OPT , optimize("O3")
#define BLU_OPT_ONLY __attribute__((optimize("O3")))
#else
#define BLU_OPT
#define BLU_OPT_ONLY
#endif

#if defined(__x86_64__) && defined(__GNUC__)
#include <xmmintrin.h>
#define BLU_X86 1
#define BLU_TARGET __attribute__((target("avx2,fma") BLU_OPT))
#define BLU_FN(n) n##_avx2
#define vec vec4
#define LANES 4
#define SPLAT(x) ((vec4){(x), (x), (x), (x)})
#define SUM(s) (s[0] + s[1] + s[2] + s[3])
#include "block_lu_kernels.h"
#undef BLU_TARGET
#undef BLU_FN
#undef vec
#undef LANES
#undef SPLAT
#undef SUM
#endif
#define BLU_TARGET BLU_OPT_ONLY
#define BLU_FN(n) n##_plain
#define vec vec2
#define LANES 2
#define SPLAT(x) ((vec2){(x), (x)})
#define SUM(s) (s[0] + s[1])
#include "block_lu_kernels.h"
#undef BLU_TARGET
#undef BLU_FN

struct blu {
    int nv, nb, ns, nedge;
    int *xadj, *adj;
    /* supernode s: pivot nodes first[s] .. first[s+1]-1 (positions), below them rows[rowp[s] .. rowp[s+1]) */
    int *order, *place;		/* position -> node, node -> position (postordered) */
    int *first, *rowp, *rows, *parent, *snode;
    int *relative;		/* per rows[] entry: its index in the parent's front */
    size_t *panel, *upper;	/* offsets of the panel (m x k) and of U12' (r x k) in fact */
    size_t *cb; size_t cbmax;	/* offset of the contribution block (r x r) on the stack */
    real *fact, *stack;
    int *pivot; real *dinv;
    double *diag, *edge, *rscale, *cscale;
    /* where an entry goes: for slot e = (i, j) with place[i] < place[j], j's row index in i's front */
    int *slot_row;
    real *w1, *w4;
    double *w2, *w3;
    double flops;
    int (*front)(int, int, real *, int, real *, int, real *, int, int *, real *);
    void (*gemv_n)(int, int, const real *, int, const real *, real *);
    void (*gemv_t)(int, int, const real *, int, const real *, real *);
};

static void *xalloc(size_t n, size_t s)
{
    void *p = NULL;
    if (posix_memalign(&p, 64, (n ? n : 1) * s)) { fprintf(stderr, "out of memory (block LU)\n"); exit(EXIT_FAILURE); }
    return p;
}

void blu_free(struct blu *b)
{
    if (!b) return;
    free(b->xadj); free(b->adj); free(b->order); free(b->place); free(b->first); free(b->rowp); free(b->rows);
    free(b->parent); free(b->snode); free(b->relative); free(b->panel); free(b->upper); free(b->cb); free(b->fact);
    free(b->stack); free(b->pivot); free(b->dinv); free(b->diag); free(b->edge); free(b->rscale); free(b->cscale);
    free(b->slot_row); free(b->w1); free(b->w2); free(b->w3); free(b->w4); free(b);
}

double *blu_diag(struct blu *b) { return b->diag; }
double *blu_edge(struct blu *b) { return b->edge; }
void blu_clear(struct blu *b)
{
    memset(b->diag, 0, (size_t)b->nv * b->nb * b->nb * sizeof(double));
    memset(b->edge, 0, (size_t)b->nedge * b->nb * b->nb * sizeof(double));
}
void blu_info(const struct blu *b, double *flops, double *entries, int *supernodes)
{
    if (flops) *flops = b->flops;
    if (entries) *entries = (double)b->upper[b->ns];
    if (supernodes) *supernodes = b->ns;
}

static int by_value(const void *a, const void *b) { return *(const int *)a - *(const int *)b; }

struct blu *blu_analyze(int nv, int nb, const int *xadj, const int *adj)
{
    struct blu *b;
    int *etree, *anc, *post, *count, *head, *next, *mark, *sn_first, *sn_parent, *merged, *kids, *colp, **pat;
    int i, j, k, s, t, n = 0, ns, nedge;
    if (nv < 1 || nb < 1 || nb > BLU_MAX_NB) return NULL;
    nedge = xadj[nv];
    b = calloc(1, sizeof *b);
    if (!b) { fprintf(stderr, "out of memory (block LU)\n"); exit(EXIT_FAILURE); }
    b->nv = nv; b->nb = nb; b->nedge = nedge;
    b->xadj = xalloc(nv + 1, sizeof(int)); memcpy(b->xadj, xadj, (nv + 1) * sizeof(int));
    b->adj = xalloc(nedge, sizeof(int)); memcpy(b->adj, adj, nedge * sizeof(int));

    /* elimination tree in the caller's order, and its postorder */
    etree = xalloc(nv, sizeof(int)); anc = xalloc(nv, sizeof(int)); post = xalloc(nv, sizeof(int));
    head = xalloc(nv + 1, sizeof(int)); next = xalloc(nv + 1, sizeof(int)); mark = xalloc(nv, sizeof(int));
    for (j = 0; j < nv; j++) {
	etree[j] = anc[j] = -1;
	for (k = xadj[j]; k < xadj[j + 1]; k++)
	    for (i = adj[k]; i != -1 && i < j; i = t) {
		t = anc[i]; anc[i] = j;
		if (t == -1) etree[i] = j;
	    }
    }
    for (i = 0; i <= nv; i++) head[i] = -1;
    for (i = nv - 1; i >= 0; i--) { t = etree[i] < 0 ? nv : etree[i]; next[i] = head[t]; head[t] = i; }
    {   /* depth first, without recursion */
	int *stack = xalloc(nv + 1, sizeof(int)), top = 0;
	for (i = head[nv]; i != -1; i = next[i]) {
	    stack[top++] = i;
	    while (top) {
		j = stack[top - 1];
		if (head[j] != -1) { stack[top++] = head[j]; head[j] = next[head[j]]; }
		else { post[n++] = j; top--; }
	    }
	}
	free(stack);
    }
    b->order = post;
    b->place = xalloc(nv, sizeof(int));
    for (i = 0; i < nv; i++) b->place[post[i]] = i;
    for (i = 0; i < nv; i++) anc[i] = etree[post[i]] < 0 ? -1 : b->place[etree[post[i]]];	/* tree by position */

    /* structure of every column (positions below it), children before parents; the lists are merged and released */
    pat = xalloc(nv, sizeof(int *)); count = xalloc(nv, sizeof(int));
    kids = xalloc(nv + 1, sizeof(int));
    for (i = 0; i <= nv; i++) { head[i] = -1; kids[i] = 0; }
    for (i = 0; i < nv; i++) mark[i] = -1;
    for (i = nv - 1; i >= 0; i--) if (anc[i] >= 0) { next[i] = head[anc[i]]; head[anc[i]] = i; kids[anc[i]]++; }
    /* fundamental supernodes are found on the fly: a column whose only child has the same structure joins it */
    sn_first = xalloc(nv + 1, sizeof(int)); b->snode = xalloc(nv, sizeof(int));
    {
	int *buf = xalloc(nv, sizeof(int));
	ns = 0;
	for (j = 0; j < nv; j++) {
	    int c, m = 0, v = post[j];
	    mark[j] = j;
	    for (k = xadj[v]; k < xadj[v + 1]; k++) {
		i = b->place[adj[k]];
		if (i > j && mark[i] != j) { mark[i] = j; buf[m++] = i; }
	    }
	    for (c = head[j]; c != -1; c = next[c])
		for (k = 0; k < count[c]; k++) { i = pat[c][k]; if (i > j && mark[i] != j) { mark[i] = j; buf[m++] = i; } }
	    qsort(buf, m, sizeof(int), by_value);
	    pat[j] = xalloc(m, sizeof(int)); memcpy(pat[j], buf, m * sizeof(int)); count[j] = m;
	    if (j > 0 && kids[j] == 1 && anc[j - 1] == j && count[j - 1] == m + 1) b->snode[j] = ns - 1;
	    else { sn_first[ns] = j; b->snode[j] = ns++; }
	}
	sn_first[ns] = nv;
	free(buf);
    }

    /* merge a supernode into its parent when they are neighbours in the postorder and few entries are added */
    sn_parent = xalloc(ns, sizeof(int)); merged = xalloc(ns, sizeof(int)); colp = xalloc(ns, sizeof(int));
    for (s = 0; s < ns; s++) {
	j = sn_first[s + 1] - 1;
	sn_parent[s] = anc[j] < 0 ? -1 : b->snode[anc[j]];
	merged[s] = s;
	colp[s] = count[j];			/* rows below the supernode */
    }
    {
	double *zeros = xalloc(ns, sizeof(double));
	int *width = xalloc(ns, sizeof(int)), *start = xalloc(ns, sizeof(int));
	for (s = 0; s < ns; s++) { zeros[s] = 0; width[s] = sn_first[s + 1] - sn_first[s]; start[s] = sn_first[s]; }
	/* from the last to the first: the child that ends right before its parent's first column */
	for (s = ns - 2; s >= 0; s--) {
	    int p = sn_parent[s], wc, wp, w;
	    double z, total, rel;
	    if (p < 0) continue;
	    while (merged[p] != p) p = merged[p];
	    if (start[p] != sn_first[s + 1]) continue;	/* another child lies between */
	    wc = width[s]; wp = width[p]; w = wc + wp;
	    /* the merged columns all get rows: parent's columns + parent's rows */
	    z = zeros[p] + zeros[s] + (double)wc * (wp + colp[p] - colp[s]);
	    total = 0.5 * w * (w + 1.0) + (double)w * colp[p];
	    rel = z / total;
	    if (!(w * nb <= 16 || (w * nb <= 48 && rel < 0.25) || (w * nb <= 96 && rel < 0.12) || rel < 0.05)) continue;
	    merged[s] = p; start[p] = start[s]; width[p] = w; zeros[p] = z;
	}
	/* final supernodes in postorder */
	b->first = xalloc(ns + 1, sizeof(int)); b->parent = xalloc(ns, sizeof(int));
	for (k = 0, s = 0; s < ns; s++) if (merged[s] == s) { b->first[k] = start[s]; next[k] = s; k++; }
	b->ns = k; b->first[k] = nv;
	free(zeros); free(width); free(start);
    }
    for (s = 0; s < b->ns; s++) for (j = b->first[s]; j < b->first[s + 1]; j++) b->snode[j] = s;
    b->rowp = xalloc(b->ns + 1, sizeof(int)); b->rowp[0] = 0;
    for (s = 0; s < b->ns; s++) b->rowp[s + 1] = b->rowp[s] + count[b->first[s + 1] - 1];
    b->rows = xalloc(b->rowp[b->ns], sizeof(int)); b->relative = xalloc(b->rowp[b->ns], sizeof(int));
    for (s = 0; s < b->ns; s++) memcpy(b->rows + b->rowp[s], pat[b->first[s + 1] - 1], count[b->first[s + 1] - 1] * sizeof(int));
    for (j = 0; j < nv; j++) free(pat[j]);

    /* storage, parents, index of every row in the parent's front, stack of contribution blocks */
    b->panel = xalloc(b->ns + 1, sizeof(size_t)); b->upper = xalloc(b->ns + 1, sizeof(size_t));
    b->cb = xalloc(b->ns + 1, sizeof(size_t));
    {
	size_t off = 0, top = 0;
	int *kid = xalloc(b->ns, sizeof(int)), maxm = 0;
	for (s = 0; s < b->ns; s++) kid[s] = -1;	/* first child on the stack */
	for (s = 0; s < b->ns; s++) {
	    size_t kk = (size_t)(b->first[s + 1] - b->first[s]) * nb, r = (size_t)(b->rowp[s + 1] - b->rowp[s]) * nb;
	    double dk = kk, dr = r;
	    if ((int)(kk + r) > maxm) maxm = kk + r;
	    b->panel[s] = off; off += (kk + r) * kk;
	    b->upper[s] = off; off += r * kk;
	    b->flops += 2.0 / 3 * dk * dk * dk + 2 * dk * dk * dr + 2 * dk * dr * dr;
	    b->parent[s] = b->rowp[s + 1] > b->rowp[s] ? b->snode[b->rows[b->rowp[s]]] : -1;
	    /* the front's Schur block is built above the children's blocks, then moved down onto them */
	    if (top + r * r > b->cbmax) b->cbmax = top + r * r;
	    b->cb[s] = kid[s] >= 0 ? b->cb[kid[s]] : top;
	    top = b->cb[s] + r * r;
	    t = b->parent[s];
	    if (t >= 0) {
		int kp = b->first[t + 1] - b->first[t], q = b->rowp[t];
		if (kid[t] < 0) kid[t] = s;
		for (i = b->rowp[s]; i < b->rowp[s + 1]; i++) {
		    if (b->rows[i] < b->first[t + 1]) b->relative[i] = b->rows[i] - b->first[t];
		    else {
			while (b->rows[q] < b->rows[i]) q++;
			b->relative[i] = kp + q - b->rowp[t];
		    }
		}
	    }
	}
	b->upper[b->ns] = b->panel[b->ns] = off;
	free(kid);
	b->fact = xalloc(off, sizeof(real)); b->stack = xalloc(b->cbmax, sizeof(real));
    }
    b->slot_row = xalloc(nedge, sizeof(int));
    for (i = 0; i < nv; i++) for (k = xadj[i]; k < xadj[i + 1]; k++) {
	int pi = b->place[i], pj = b->place[adj[k]];
	b->slot_row[k] = -1;
	if (pi > pj) continue;
	s = b->snode[pi];
	if (pj < b->first[s + 1]) b->slot_row[k] = pj - b->first[s];
	else {
	    int *at = bsearch(&pj, b->rows + b->rowp[s], b->rowp[s + 1] - b->rowp[s], sizeof(int), by_value);
	    b->slot_row[k] = b->first[s + 1] - b->first[s] + (int)(at - (b->rows + b->rowp[s]));
	}
    }
    n = nv * nb;
    b->pivot = xalloc(n, sizeof(int)); b->dinv = xalloc(n, sizeof(real));
    b->diag = xalloc((size_t)n * nb, sizeof(double)); b->edge = xalloc((size_t)nedge * nb * nb, sizeof(double));
    b->rscale = xalloc(n, sizeof(double)); b->cscale = xalloc(n, sizeof(double));
    b->w1 = xalloc(n, sizeof(real)); b->w2 = xalloc(n, sizeof(double)); b->w3 = xalloc(n, sizeof(double));
    b->w4 = xalloc(n, sizeof(real));
    b->front = front_plain; b->gemv_n = gemv_n_plain; b->gemv_t = gemv_t_plain;
#ifdef BLU_X86
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) {
	b->front = front_avx2; b->gemv_n = gemv_n_avx2; b->gemv_t = gemv_t_avx2;
    }
#endif
    free(etree); free(anc); free(head); free(next); free(mark); free(count); free(kids); free(pat); free(sn_first);
    free(sn_parent); free(merged); free(colp);
    return b;
}

/* tiny products count as zero: denormal numbers are slow and mean nothing here */
#ifdef BLU_X86
#define FLUSH_ON { unsigned int mxcsr = _mm_getcsr(); _mm_setcsr(mxcsr | 0x8040)
#define FLUSH_OFF _mm_setcsr(mxcsr); }
#else
#define FLUSH_ON {
#define FLUSH_OFF }
#endif

/* columns to largest entry 1, then rows to largest entry 1 */
static int equilibrate(struct blu *b)
{
    int nb = b->nb, i, k, r, c, n = b->nv * nb;
    double *rs = b->rscale, *cs = b->cscale;
    for (i = 0; i < n; i++) cs[i] = rs[i] = 0.0;
    for (i = 0; i < b->nv; i++) {
	const double *v = b->diag + (size_t)i * nb * nb;
	for (r = 0; r < nb; r++) for (c = 0; c < nb; c++) { double x = fabs(v[r * nb + c]); if (!(x <= 1e300)) return 1; if (x > cs[i * nb + c]) cs[i * nb + c] = x; }
	for (k = b->xadj[i]; k < b->xadj[i + 1]; k++) {
	    double *cj = cs + b->adj[k] * nb;
	    v = b->edge + (size_t)k * nb * nb;
	    for (r = 0; r < nb; r++) for (c = 0; c < nb; c++) { double x = fabs(v[r * nb + c]); if (!(x <= 1e300)) return 1; if (x > cj[c]) cj[c] = x; }
	}
    }
    for (i = 0; i < n; i++) { if (!(cs[i] > 0.0) || cs[i] > 1e300) return 1; cs[i] = 1.0 / cs[i]; }
    for (i = 0; i < b->nv; i++) {
	const double *v = b->diag + (size_t)i * nb * nb;
	double *ri = rs + i * nb;
	const double *cj = cs + i * nb;
	for (r = 0; r < nb; r++) for (c = 0; c < nb; c++) { double x = fabs(v[r * nb + c]) * cj[c]; if (x > ri[r]) ri[r] = x; }
	for (k = b->xadj[i]; k < b->xadj[i + 1]; k++) {
	    cj = cs + b->adj[k] * nb;
	    v = b->edge + (size_t)k * nb * nb;
	    for (r = 0; r < nb; r++) for (c = 0; c < nb; c++) { double x = fabs(v[r * nb + c]) * cj[c]; if (x > ri[r]) ri[r] = x; }
	}
    }
    for (i = 0; i < n; i++) { if (!(rs[i] > 0.0) || rs[i] > 1e300) return 1; rs[i] = 1.0 / rs[i]; }
    return 0;
}

int blu_factor(struct blu *b)
{
    const int nb = b->nb, nb2 = nb * nb;
    int s, j, r, c, e, *kidhead, *kidnext;
    int bad = 0;
    if (equilibrate(b)) return 1;
    FLUSH_ON;
    kidhead = xalloc(b->ns, sizeof(int)); kidnext = xalloc(b->ns, sizeof(int));
    for (s = 0; s < b->ns; s++) kidhead[s] = -1;
    for (s = b->ns - 1; s >= 0; s--) if (b->parent[s] >= 0) { kidnext[s] = kidhead[b->parent[s]]; kidhead[b->parent[s]] = s; }
    for (s = 0; s < b->ns && !bad; s++) {
	const int f = b->first[s], w = b->first[s + 1] - f, h = b->rowp[s + 1] - b->rowp[s];
	const int K = w * nb, R = h * nb, M = K + R;
	real *P = b->fact + b->panel[s], *Ut = b->fact + b->upper[s], *S;
	int dropped;
	int ch, last = -1;
	size_t top;
	memset(P, 0, ((size_t)M * K + (size_t)R * K) * sizeof(real));
	/* original entries, equilibrated */
	for (j = 0; j < w; j++) {
	    const int v = b->order[f + j];
	    const double *rv = b->rscale + v * nb, *cv = b->cscale + v * nb, *a = b->diag + (size_t)v * nb2;
	    for (r = 0; r < nb; r++) for (c = 0; c < nb; c++) P[(j * nb + r) + (size_t)(j * nb + c) * M] = a[r * nb + c] * rv[r] * cv[c];
	    for (e = b->xadj[v]; e < b->xadj[v + 1]; e++) {
		const int at = b->slot_row[e], u = b->adj[e];
		const double *cu = b->cscale + u * nb;
		if (at < 0) continue;
		/* (v,u): row of v, column of u */
		a = b->edge + (size_t)e * nb2;
		if (at < w)
		    for (r = 0; r < nb; r++) for (c = 0; c < nb; c++) P[(j * nb + r) + (size_t)(at * nb + c) * M] = a[r * nb + c] * rv[r] * cu[c];
		else
		    for (r = 0; r < nb; r++) for (c = 0; c < nb; c++) Ut[((at - w) * nb + c) + (size_t)(j * nb + r) * R] = a[r * nb + c] * rv[r] * cu[c];
	    }
	}
	/* (u,v) for u after v: walk the rows of u through the reverse slots */
	for (j = 0; j < w; j++) {
	    const int v = b->order[f + j];
	    const double *cv = b->cscale + v * nb;
	    for (e = b->xadj[v]; e < b->xadj[v + 1]; e++) {
		const int at = b->slot_row[e], u = b->adj[e];
		const double *ru = b->rscale + u * nb, *a;
		int q;
		if (at < 0) continue;
		for (q = b->xadj[u]; b->adj[q] != v; q++) ;
		a = b->edge + (size_t)q * nb2;
		for (r = 0; r < nb; r++) for (c = 0; c < nb; c++) P[(at * nb + r) + (size_t)(j * nb + c) * M] = a[r * nb + c] * ru[r] * cv[c];
	    }
	}
	/* the Schur block starts above the children's blocks */
	top = b->cb[s];
	for (ch = kidhead[s]; ch >= 0; ch = kidnext[ch]) last = ch;
	if (last >= 0) { size_t q = (size_t)(b->rowp[last + 1] - b->rowp[last]) * nb; top = b->cb[last] + q * q; }
	S = b->stack + top;
	memset(S, 0, (size_t)R * R * sizeof(real));
	/* children: extend-add */
	for (ch = kidhead[s]; ch >= 0; ch = kidnext[ch]) {
	    const int *rel = b->relative + b->rowp[ch], hc = b->rowp[ch + 1] - b->rowp[ch], Rc = hc * nb;
	    const real *C = b->stack + b->cb[ch];
	    int cj, ci, inside = 0;
	    while (inside < hc && rel[inside] < w) inside++;
	    for (cj = 0; cj < hc; cj++) for (c = 0; c < nb; c++) {
		const real *src = C + (size_t)(cj * nb + c) * Rc;
		if (cj < inside) {
		    real *dst = P + (size_t)(rel[cj] * nb + c) * M;
		    for (ci = 0; ci < hc; ci++) { real *d = dst + rel[ci] * nb; const real *q = src + ci * nb; for (r = 0; r < nb; r++) d[r] += q[r]; }
		}
		else {
		    const int col = (rel[cj] - w) * nb + c;
		    real *dst = S + (size_t)col * R;
		    for (ci = 0; ci < inside; ci++) { real *d = Ut + col + (size_t)(rel[ci] * nb) * R; const real *q = src + ci * nb; for (r = 0; r < nb; r++) d[(size_t)r * R] += q[r]; }
		    for (; ci < hc; ci++) { real *d = dst + (size_t)(rel[ci] - w) * nb; const real *q = src + ci * nb; for (r = 0; r < nb; r++) d[r] += q[r]; }
		}
	    }
	}
	dropped = b->front(K, R, P, M, Ut, R, S, R, b->pivot + f * nb, b->dinv + f * nb);
	if (dropped < 0) bad = 1;
	if (top != b->cb[s]) memmove(b->stack + b->cb[s], S, (size_t)R * R * sizeof(real));
    }
    FLUSH_OFF;
    free(kidhead); free(kidnext);
    return bad;
}

/* y = L U \ y in the equilibrated system, y ordered by position */
static void substitute(struct blu *b, real *y, real *t)
{
    const int nb = b->nb;
    int s, i, j, r, p;
    for (s = 0; s < b->ns; s++) {
	const int f = b->first[s] * nb, K = (b->first[s + 1] - b->first[s]) * nb, h = b->rowp[s + 1] - b->rowp[s], R = h * nb, M = K + R;
	const real *P = b->fact + b->panel[s];
	const int *rows = b->rows + b->rowp[s];
	real *x = y + f;
	for (j = 0; j < K; j++) if ((p = b->pivot[f + j]) != j) { real q = x[j]; x[j] = x[p]; x[p] = q; }
	for (j = 0; j < K; j += 8) {
	    int jb = K - j < 8 ? K - j : 8;
	    for (i = j; i < j + jb; i++) { real q = x[i]; for (r = i + 1; r < j + jb; r++) x[r] -= P[r + (size_t)i * M] * q; }
	    if (j + jb < K) b->gemv_n(K - j - jb, jb, P + (j + jb) + (size_t)j * M, M, x + j, x + j + jb);
	}
	if (R) {
	    for (i = 0; i < h; i++) for (r = 0; r < nb; r++) t[i * nb + r] = y[rows[i] * nb + r];
	    b->gemv_n(R, K, P + K, M, x, t);
	    for (i = 0; i < h; i++) for (r = 0; r < nb; r++) y[rows[i] * nb + r] = t[i * nb + r];
	}
    }
    for (s = b->ns - 1; s >= 0; s--) {
	const int f = b->first[s] * nb, K = (b->first[s + 1] - b->first[s]) * nb, h = b->rowp[s + 1] - b->rowp[s], R = h * nb, M = K + R;
	const real *P = b->fact + b->panel[s], *Ut = b->fact + b->upper[s];
	const int *rows = b->rows + b->rowp[s];
	real *x = y + f;
	if (R) {
	    for (i = 0; i < h; i++) for (r = 0; r < nb; r++) t[i * nb + r] = y[rows[i] * nb + r];
	    b->gemv_t(R, K, Ut, R, t, x);
	}
	for (j = (K - 1) / 8 * 8; j >= 0; j -= 8) {
	    int jb = K - j < 8 ? K - j : 8;
	    for (i = j + jb - 1; i >= j; i--) { real q = x[i] *= b->dinv[f + i]; for (r = j; r < i; r++) x[r] -= P[r + (size_t)i * M] * q; }
	    if (j > 0) b->gemv_n(j, jb, P + (size_t)j * M, M, x + j, x);
	}
    }
}

/* res = rhs - A x and den = |A| |x| + |rhs| */
static void residual(const struct blu *b, const double *rhs, const double *x, double *res, double *den)
{
    const int nb = b->nb, nb2 = nb * nb;
    int i, k, r, c;
    for (i = 0; i < b->nv; i++) {
	double *ri = res + i * nb, *di = den + i * nb;
	const double *v = b->diag + (size_t)i * nb2, *xj = x + i * nb;
	for (r = 0; r < nb; r++) {
	    double q = rhs[i * nb + r], d = fabs(q);
	    for (c = 0; c < nb; c++) { double z = v[r * nb + c] * xj[c]; q -= z; d += fabs(z); }
	    ri[r] = q; di[r] = d;
	}
	for (k = b->xadj[i]; k < b->xadj[i + 1]; k++) {
	    v = b->edge + (size_t)k * nb2; xj = x + b->adj[k] * nb;
	    for (r = 0; r < nb; r++) {
		double q = ri[r], d = di[r];
		for (c = 0; c < nb; c++) { double z = v[r * nb + c] * xj[c]; q -= z; d += fabs(z); }
		ri[r] = q; di[r] = d;
	    }
	}
    }
}

/* out = weight * A in */
static void multiply(const struct blu *b, const double *weight, const double *in, double *out)
{
    const int nb = b->nb, nb2 = nb * nb;
    int i, k, r, c;
    for (i = 0; i < b->nv; i++) {
	double sum[BLU_MAX_NB];
	const double *v = b->diag + (size_t)i * nb2, *xj = in + i * nb;
	for (r = 0; r < nb; r++) { double q = 0.0; for (c = 0; c < nb; c++) q += v[r * nb + c] * xj[c]; sum[r] = q; }
	for (k = b->xadj[i]; k < b->xadj[i + 1]; k++) {
	    v = b->edge + (size_t)k * nb2; xj = in + b->adj[k] * nb;
	    for (r = 0; r < nb; r++) { double q = 0.0; for (c = 0; c < nb; c++) q += v[r * nb + c] * xj[c]; sum[r] += q; }
	}
	for (r = 0; r < nb; r++) out[i * nb + r] = sum[r] * weight[i * nb + r];
    }
}

/* z = (L U)^-1 v with the kept factor */
static void precondition(struct blu *b, const double *v, double *z)
{
    const int nb = b->nb, n = b->nv * nb;
    real *y = b->w1;
    double largest = 0.0, scale;
    int i, r, nonfinite = 0;
    for (i = 0; i < n; i++) {
	double q = fabs(v[i] * b->rscale[i]);
	if (!(v[i] >= -1e308 && v[i] <= 1e308)) { nonfinite = 1; break; }
	if (q > largest) largest = q;
    }
    if (nonfinite) { for (i = 0; i < n; i++) z[i] = NAN; return; }
    if (largest > 1e-290 && largest < 1e290) {
	scale = 1.0 / largest;
	for (i = 0; i < b->nv; i++) { int u = b->order[i]; for (r = 0; r < nb; r++) y[i * nb + r] = v[u * nb + r] * b->rscale[u * nb + r] * scale; }
	FLUSH_ON;
	substitute(b, y, b->w4);
	FLUSH_OFF;
	for (i = 0; i < b->nv; i++) { int u = b->order[i]; for (r = 0; r < nb; r++) z[u * nb + r] = y[i * nb + r] * b->cscale[u * nb + r] * largest; }
	return;
    }
    /* extreme scale (subnormal or overflow in v * rscale): split the power-of-two exponent so neither product overflows */
    {
	int emax = -1000000, any = 0, ea, eb;
	for (i = 0; i < n; i++) if (v[i] != 0.0) {
	    int ev, er;
	    (void)frexp(v[i], &ev); (void)frexp(b->rscale[i], &er);
	    if (!any || ev + er > emax) emax = ev + er;
	    any = 1;
	}
	if (!any) { memset(z, 0, (size_t)n * sizeof(double)); return; }
	ea = emax / 2; eb = emax - ea;
	for (i = 0; i < b->nv; i++) {
	    int u = b->order[i];
	    for (r = 0; r < nb; r++)
		y[i * nb + r] = ldexp(v[u * nb + r], -ea) * ldexp(b->rscale[u * nb + r], -eb);
	}
	FLUSH_ON;
	substitute(b, y, b->w4);
	FLUSH_OFF;
	for (i = 0; i < b->nv; i++) {
	    int u = b->order[i];
	    for (r = 0; r < nb; r++) {
		int ey, ec;
		double my = frexp(y[i * nb + r], &ey), mc = frexp(b->cscale[u * nb + r], &ec);
		z[u * nb + r] = ldexp(my * mc, ey + ec + emax);
	    }
	}
    }
}

static double dot(int n, const double *x, const double *y)
{
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    int i;
    for (i = 0; i + 4 <= n; i += 4) { s0 += x[i] * y[i]; s1 += x[i + 1] * y[i + 1]; s2 += x[i + 2] * y[i + 2]; s3 += x[i + 3] * y[i + 3]; }
    for (; i < n; i++) s0 += x[i] * y[i];
    return (s0 + s1) + (s2 + s3);
}

/* Solve A x = rhs for the present entries; the factor is that of the same or of earlier entries.  One substitution,
 * then GMRES preconditioned with the factor.  The residual is weighted with 1 / (|A||x| + |rhs|), so its 2-norm bounds
 * the componentwise backward error.  At most `most` substitutions; returns their number, 0 = not reached (x is then
 * of no use). */
int blu_solve(struct blu *b, const double *rhs, double *x, double accuracy, int most)
{
    enum { M = BLU_MOST };
    const int n = b->nv * b->nb;
    double H[M + 1][M], cs[M], sn[M], g[M + 1], y[M], beta, first;
    double *V, *Z, *den = b->w3, *res = b->w2, *t;
    int i, j, k, done = 0, ok = 1;
    if (most > M) most = M;
    if (most < 2) return 0;
    precondition(b, rhs, x);
    residual(b, rhs, x, res, den);
    for (beta = 0.0, i = 0; i < n; i++) {
	double d = den[i];
	if (!(d >= 0.0 && d <= 1e300)) return 0;
	if (fabs(res[i]) > accuracy * d) ok = 0;
	den[i] = d > 1e-300 ? 1.0 / d : d > 0.0 ? 1e300 : 1.0;
	res[i] *= den[i];
	beta += res[i] * res[i];
    }
    beta = sqrt(beta);
    if (!(beta <= 1e300)) return 0;
    if (ok && beta <= accuracy) return 1;
    V = malloc((size_t)n * most * sizeof(double)); Z = malloc((size_t)n * most * sizeof(double));
    t = malloc((size_t)n * sizeof(double));
    if (!V || !Z || !t) { free(V); free(Z); free(t); return 0; }
    for (i = 0; i < n; i++) V[i] = res[i] / beta;
    memset(g, 0, sizeof g); g[0] = first = beta;
    for (k = 0; k + 1 < most; k++) {
	double *v = V + (size_t)k * n, *z = Z + (size_t)k * n, *w = V + (size_t)(k + 1) * n, h, q;
	for (i = 0; i < n; i++) t[i] = v[i] / den[i];
	precondition(b, t, z);
	multiply(b, den, z, w);
	for (j = 0; j <= k; j++) {
	    const double *u = V + (size_t)j * n;
	    H[j][k] = h = dot(n, w, u);
	    for (i = 0; i < n; i++) w[i] -= h * u[i];
	}
	h = sqrt(dot(n, w, w));
	if (!(h <= 1e300)) break;
	H[k + 1][k] = h;
	if (h > 0.0) for (i = 0; i < n; i++) w[i] /= h;
	for (j = 0; j < k; j++) { q = cs[j] * H[j][k] + sn[j] * H[j + 1][k]; H[j + 1][k] = cs[j] * H[j + 1][k] - sn[j] * H[j][k]; H[j][k] = q; }
	q = hypot(H[k][k], h);
	if (!(q > 0.0)) break;
	cs[k] = H[k][k] / q; sn[k] = h / q; H[k][k] = q;
	g[k + 1] = -sn[k] * g[k]; g[k] *= cs[k];
	if (fabs(g[k + 1]) <= 0.5 * accuracy) { done = k + 1; break; }
	/* at the mean rate so far, will the rest be enough? */
	if (k >= 1 && fabs(g[k + 1]) * pow(fabs(g[k + 1]) / first, (double)(most - 2 - k) / (k + 1)) > accuracy) break;
    }
    if (done) {
	for (j = done - 1; j >= 0; j--) {
	    double q = g[j];
	    for (i = j + 1; i < done; i++) q -= H[j][i] * y[i];
	    y[j] = q / H[j][j];
	}
	for (j = 0; j < done; j++) { const double *z = Z + (size_t)j * n; for (i = 0; i < n; i++) x[i] += y[j] * z[i]; }
	/* the residual itself, not GMRES's estimate of it, decides */
	residual(b, rhs, x, res, den);
	for (i = 0; i < n; i++) if (!(fabs(res[i]) <= accuracy * den[i])) { done = -1; break; }
	done = done < 0 ? 0 : done + 1;
    }
    free(V); free(Z); free(t);
    return done;
}
