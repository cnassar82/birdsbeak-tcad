/*************************************************************************
 *									 *
 *     Copyright c 1984 The board of trustees of the Leland Stanford 	 *
 *                      Junior University. All rights reserved.		 *
 *     This subroutine may not be used outside of the SUPREM4 computer	 *
 *     program without the prior written consent of Stanford University. *
 *									 *
 *     Copyright c 1991 The board of regents of the University of 	 *
 *                      Florida.  All rights reserved.			 *
 *     This subroutine may not be used outside of the SUPREM4 computer	 *
 *     program without the prior written consent of the University of 	 *
 *     Florida.								 *
 *									 *
 *									 *
 *************************************************************************/
/*   solblk.c                Version 5.1     */
/*   Last Modification : 7/3/91 10:44:19 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef convexvc
#include <fastmath.h>
#else
#include <math.h>
#endif
#ifdef SUPREM_FE_UMFPACK
#include <suitesparse/umfpack.h>
#endif
#include "global.h"
#include "constant.h"
#include "sysdep.h"
#include "diffuse.h"
#include "impurity.h"
#include "matrix.h"
#include "fivestream.h"
#include "block_lu.h"
extern double norm2();

#define BLKERR 1.0e-2

#ifdef SUPREM_FE_UMFPACK
static void *umf_sym = NULL;
static void *umf_num = NULL;
static int *umf_Ap = NULL;
static int *umf_Ai = NULL;
static double *umf_Ax = NULL;
static int umf_N = 0;
static int umf_nnz = 0;

static void umf_free_cache(void)
{
    if (umf_num) { umfpack_di_free_numeric(&umf_num); umf_num = NULL; }
    if (umf_sym) { umfpack_di_free_symbolic(&umf_sym); umf_sym = NULL; }
    free(umf_Ap); umf_Ap = NULL;
    free(umf_Ai); umf_Ai = NULL;
    free(umf_Ax); umf_Ax = NULL;
    umf_N = 0;
    umf_nnz = 0;
}

static int umfpack_solve_blocks(int nv, int lnsol, int *lsol, double *wrkspc[], int factor)
{
    const char *env = getenv("SUPREM4_DIFF_SOLVER");
    if (env && strcmp(env, "blklu") == 0) return 0;

    int neq = nv * lnsol;
    if (neq <= 0) return 1;

    double Control[UMFPACK_CONTROL], Info[UMFPACK_INFO];
    umfpack_di_defaults(Control);
    /* Disable iterative refinement overhead when already at machine precision */
    Control[UMFPACK_IRSTEP] = 2;

    if (factor || umf_num == NULL || neq != umf_N) {
        int *row_cnt = (int *)calloc((size_t)(neq + 1), sizeof(int));
        int *Ap = (int *)malloc((size_t)(neq + 1) * sizeof(int));
        int *cursor = NULL;
        int *Ai = NULL;
        double *Ax = NULL;
        int bi, bj, vi, j, nnz, r, same_pat = 0;
        int status;

        if (!row_cnt || !Ap) { free(row_cnt); free(Ap); return 0; }

        /* Pass 1: count nonzeros per row */
        for (bi = 0; bi < lnsol; bi++) {
            int si = lsol[bi];
            for (bj = 0; bj < lnsol; bj++) {
                int sj = lsol[bj];
                int bt = blktype[si][sj];
                if (bt == B_NONE) continue;
                if (bt == B_DIAG || bia[si][sj] == NULL) {
                    for (vi = 0; vi < nv; vi++) row_cnt[vi * lnsol + bi]++;
                } else {
                    int *tia = bia[si][sj];
                    for (vi = 0; vi < nv; vi++) {
                        int end = tia[vi + 1];
                        row_cnt[vi * lnsol + bi] += 1 + (end - tia[vi]);
                        for (j = tia[vi]; j < end; j++)
                            row_cnt[tia[j] * lnsol + bi]++;
                    }
                }
            }
        }

        Ap[0] = 0;
        for (r = 0; r < neq; r++) Ap[r + 1] = Ap[r] + row_cnt[r];
        nnz = Ap[neq];

        Ai = (int *)malloc((size_t)(nnz > 0 ? nnz : 1) * sizeof(int));
        Ax = (double *)malloc((size_t)(nnz > 0 ? nnz : 1) * sizeof(double));
        cursor = (int *)malloc((size_t)neq * sizeof(int));
        if (!Ai || !Ax || !cursor) {
            free(row_cnt); free(Ap); free(Ai); free(Ax); free(cursor);
            return 0;
        }
        memcpy(cursor, Ap, (size_t)neq * sizeof(int));

        /* Pass 2: scatter CSR entries (A^T in CSC for UMFPACK_At) */
        for (bi = 0; bi < lnsol; bi++) {
            int si = lsol[bi];
            for (bj = 0; bj < lnsol; bj++) {
                int sj = lsol[bj];
                int bt = blktype[si][sj];
                double *ab = a[si][sj];
                if (bt == B_NONE) continue;
                if (bt == B_DIAG || bia[si][sj] == NULL) {
                    for (vi = 0; vi < nv; vi++) {
                        int rr = vi * lnsol + bi;
                        int pos = cursor[rr]++;
                        Ai[pos] = vi * lnsol + bj;
                        Ax[pos] = ab[vi];
                    }
                } else {
                    int *tia = bia[si][sj];
                    int tao = baoff[si][sj];
                    for (vi = 0; vi < nv; vi++) {
                        int rr = vi * lnsol + bi;
                        int pos = cursor[rr]++;
                        int end = tia[vi + 1];
                        Ai[pos] = vi * lnsol + bj;
                        Ax[pos] = ab[vi];
                        for (j = tia[vi]; j < end; j++) {
                            int vj = tia[j];
                            int p1 = cursor[rr]++;
                            int p2 = cursor[vj * lnsol + bi]++;
                            Ai[p1] = vj * lnsol + bj;
                            Ax[p1] = ab[j + tao];
                            Ai[p2] = vi * lnsol + bj;
                            Ax[p2] = ab[j];
                        }
                    }
                }
            }
        }
        free(row_cnt);
        free(cursor);

        /* Sort column indices within each row (parallelized with OpenMP) */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (r = 0; r < neq; r++) {
            int p, q, lo = Ap[r], hi = Ap[r + 1];
            for (p = lo + 1; p < hi; p++) {
                int ci = Ai[p];
                double cv = Ax[p];
                q = p - 1;
                while (q >= lo && Ai[q] > ci) {
                    Ai[q + 1] = Ai[q];
                    Ax[q + 1] = Ax[q];
                    q--;
                }
                Ai[q + 1] = ci;
                Ax[q + 1] = cv;
            }
        }

        if (umf_sym != NULL && neq == umf_N && nnz == umf_nnz &&
            memcmp(Ap, umf_Ap, (size_t)(neq + 1) * sizeof(int)) == 0 &&
            memcmp(Ai, umf_Ai, (size_t)nnz * sizeof(int)) == 0) {
            same_pat = 1;
        }

        if (!same_pat) {
            umf_free_cache();
            status = umfpack_di_symbolic(neq, neq, Ap, Ai, Ax, &umf_sym, Control, Info);
            if (status != UMFPACK_OK) {
                free(Ap); free(Ai); free(Ax);
                return 0;
            }
            umf_Ap = Ap;
            umf_Ai = Ai;
            umf_Ax = Ax;
            umf_N = neq;
            umf_nnz = nnz;
        } else {
            free(Ap);
            free(Ai);
            free(umf_Ax);
            umf_Ax = Ax;
            if (umf_num) { umfpack_di_free_numeric(&umf_num); umf_num = NULL; }
        }

        status = umfpack_di_numeric(umf_Ap, umf_Ai, umf_Ax, umf_sym, &umf_num, Control, Info);
        /* Oxidant under a closed film (nitride) has no source and no sink: its rows fix it up to a constant and the
         * matrix is singular.  The fallback below copes with the few fields of the old models, not with the coupled
         * pairs of five.stream.  There, add 1e-13 of the row's largest entry to the diagonal and factor again.  The
         * old models keep the fallback, so their results do not change (2026-12-27). */
        if (status == UMFPACK_WARNING_singular_matrix && five_on()) {
            for (r = 0; r < neq; r++) {
                int p, d = -1;
                double m = 0.0;
                for (p = umf_Ap[r]; p < umf_Ap[r + 1]; p++) {
                    if (fabs(umf_Ax[p]) > m) m = fabs(umf_Ax[p]);
                    if (umf_Ai[p] == r) d = p;
                }
                if (d >= 0) umf_Ax[d] += (umf_Ax[d] < 0.0 ? -1.0e-13 : 1.0e-13) * (m > 0.0 ? m : 1.0);
            }
            if (umf_num) { umfpack_di_free_numeric(&umf_num); umf_num = NULL; }
            status = umfpack_di_numeric(umf_Ap, umf_Ai, umf_Ax, umf_sym, &umf_num, Control, Info);
        }
        if (status != UMFPACK_OK) {
            if (umf_num) { umfpack_di_free_numeric(&umf_num); umf_num = NULL; }
            return 0;
        }
    }

    {
        double *b = (double *)malloc((size_t)neq * sizeof(double));
        double *x = (double *)malloc((size_t)neq * sizeof(double));
        int vi, bi, status;
        if (!b || !x) { free(b); free(x); return 0; }
        for (bi = 0; bi < lnsol; bi++) {
            double *ri = rhs[lsol[bi]];
            for (vi = 0; vi < nv; vi++) b[vi * lnsol + bi] = ri[vi];
        }
        status = umfpack_di_solve(UMFPACK_At, umf_Ap, umf_Ai, umf_Ax, x, b, umf_num, Control, Info);
        if (status == UMFPACK_OK) {
            for (bi = 0; bi < lnsol; bi++) {
                double *wi = wrkspc[lsol[bi]];
                for (vi = 0; vi < nv; vi++) wi[vi] = x[vi * lnsol + bi];
            }
        }
        free(b);
        free(x);
        return (status == UMFPACK_OK) ? 1 : 0;
    }
}
#endif

/* ---------------------------------------------------------------- block LU (math/block_lu.c), 2026-12-28
 * The fields to solve fall into groups that no block couples (dopants with Psi eliminated, oxidant, ...); every group
 * is a separate system of dense field blocks.  The groups, their node graph and the place of every matrix entry are
 * kept until the block types or the mesh connectivity change.
 * SUPREM4_DIFF_SOLVER = umfpack | blklu: the earlier solvers. */
#define GROUP_ACCURACY 1.0e-11	/* componentwise backward error; a solution above it goes to UMFPACK */
#define KEPT_ACCURACY 1.0e-8	/* with a kept factor: of a Newton UPDATE, which the next iteration corrects */
#define SOLVE_KINDS 20
long solver_calls, solver_factors, solver_general;	/* systems, block LU factors made, groups handed to the general solver */
long solver_kept[SOLVE_KINDS][3];	/* per kind: groups solved with a kept factor, not solved, substitutions */
int solve_kind = 0;		/* what is solved: time stage and Newton iteration (soldif) */
struct group {
    int nsol, sol[MAXIMP];
    struct blu *lu;
    int npat;			/* the index arrays (ia, ia_d) its blocks use, and where their entries go */
    int *pat[4];		/* valid during the analysis only */
    int begin[4], end[4];	/* first and last entry of each */
    int *up[4], *lo[4];
    int patof[MAXIMP][MAXIMP];	/* pattern of block (row, column) of the group; -1 diagonal, -2 none */
    int *xadj;
    int factored;		/* lu holds a factor, */
    int most;			/* which may serve later entries for this many substitutions, */
    int rest[SOLVE_KINDS], pause[SOLVE_KINDS];	/* not tried for the next `rest` solves of a kind that failed */
};
static struct {
    int nv, lnsol, lsol[MAXIMP], type[MAXIMP][MAXIMP];
    int ncopy, *copy[4];		/* the index arrays at analysis time, copied: the originals go with the mesh */
    int copyof[MAXIMP][MAXIMP];		/* which of them a block had, -1 none */
    int ngroup;
    struct group group[MAXIMP];
} blocks;

static void blocks_free(void)
{
    int g, k;
    for (g = 0; g < blocks.ngroup; g++) {
	struct group *q = &blocks.group[g];
	blu_free(q->lu);
	free(q->xadj);
	for (k = 0; k < q->npat; k++) { free(q->up[k]); free(q->lo[k]); }
    }
    for (k = 0; k < blocks.ncopy; k++) free(blocks.copy[k]);
    memset(&blocks, 0, sizeof blocks);
}

static int *block_index(int si, int sj)
{
    return blktype[si][sj] == B_NONE || blktype[si][sj] == B_DIAG ? NULL : bia[si][sj];
}

/* is the kept analysis that of the present system? */
static int blocks_current(int nv, int lnsol, int *lsol)
{
    int bi, bj, k, *same[4] = { NULL, NULL, NULL, NULL };
    if (blocks.nv != nv || blocks.lnsol != lnsol) return 0;
    for (bi = 0; bi < lnsol; bi++) if (blocks.lsol[bi] != lsol[bi]) return 0;
    for (bi = 0; bi < lnsol; bi++) for (bj = 0; bj < lnsol; bj++) {
	int *ix = block_index(lsol[bi], lsol[bj]);
	if (blocks.type[bi][bj] != (blktype[lsol[bi]][lsol[bj]] == B_NONE ? 0 : ix ? 2 : 1)) return 0;
	k = blocks.copyof[bi][bj];
	if (!ix || same[k] == ix) continue;		/* same[k]: this array was found equal to copy k */
	if (same[k] || ix[nv] != blocks.copy[k][nv] || memcmp(ix, blocks.copy[k], (size_t)ix[nv] * sizeof(int))) return 0;
	same[k] = ix;
    }
    return 1;
}

static int blocks_analyze(int nv, int lnsol, int *lsol)
{
    int bi, bj, g, k, i, j, of[MAXIMP], *source[4];
    blocks_free();
    for (bi = 0; bi < lnsol; bi++) of[bi] = bi;
    for (k = 0; k < lnsol; k++)
	for (bi = 0; bi < lnsol; bi++) for (bj = 0; bj < lnsol; bj++)
	    if (blktype[lsol[bi]][lsol[bj]] != B_NONE && of[bi] != of[bj]) {
		int from = of[bi] > of[bj] ? of[bi] : of[bj], to = of[bi] > of[bj] ? of[bj] : of[bi];
		for (i = 0; i < lnsol; i++) if (of[i] == from) of[i] = to;
	    }
    blocks.nv = nv; blocks.lnsol = lnsol;
    for (bi = 0; bi < lnsol; bi++) {
	blocks.lsol[bi] = lsol[bi];
	for (bj = 0; bj < lnsol; bj++) {
	    int *ix = block_index(lsol[bi], lsol[bj]);
	    blocks.type[bi][bj] = blktype[lsol[bi]][lsol[bj]] == B_NONE ? 0 : ix ? 2 : 1;
	    blocks.copyof[bi][bj] = -1;
	    if (!ix) continue;
	    for (k = 0; k < blocks.ncopy; k++) if (source[k] == ix) break;
	    if (k == 4) return 0;
	    blocks.copyof[bi][bj] = k;
	    if (k < blocks.ncopy) continue;
	    source[k] = ix;
	    blocks.copy[k] = (int *)malloc((size_t)ix[nv] * sizeof(int));
	    if (!blocks.copy[k]) return 0;
	    memcpy(blocks.copy[k], ix, (size_t)ix[nv] * sizeof(int));
	    blocks.ncopy++;
	}
    }
    for (g = 0; g < lnsol; g++) {
	struct group *q;
	int *cnt, *adj, *fill, m = 0;
	if (of[g] != g) continue;
	q = &blocks.group[blocks.ngroup++];
	for (bi = 0; bi < lnsol; bi++) if (of[bi] == g) q->sol[q->nsol++] = lsol[bi];
	for (bi = 0; bi < q->nsol; bi++) for (bj = 0; bj < q->nsol; bj++) {
	    int *ix = block_index(q->sol[bi], q->sol[bj]);
	    q->patof[bi][bj] = blktype[q->sol[bi]][q->sol[bj]] == B_NONE ? -2 : -1;
	    if (!ix) continue;
	    for (k = 0; k < q->npat; k++) if (q->pat[k] == ix) break;
	    if (k == q->npat) q->pat[q->npat++] = ix;
	    q->patof[bi][bj] = k;
	}
	/* node graph: the union of the patterns */
	cnt = (int *)calloc((size_t)nv + 1, sizeof(int));
	for (k = 0; k < q->npat; k++) for (i = 0; i < nv; i++) for (j = q->pat[k][i]; j < q->pat[k][i + 1]; j++) { cnt[i]++; cnt[q->pat[k][j]]++; m += 2; }
	q->xadj = (int *)malloc(((size_t)nv + 1) * sizeof(int));
	adj = (int *)malloc(((size_t)m + 1) * sizeof(int));
	fill = (int *)malloc(((size_t)nv + 1) * sizeof(int));
	if (!cnt || !q->xadj || !adj || !fill) { free(cnt); free(adj); free(fill); return 0; }
	q->xadj[0] = 0;
	for (i = 0; i < nv; i++) { q->xadj[i + 1] = q->xadj[i] + cnt[i]; fill[i] = q->xadj[i]; }
	for (k = 0; k < q->npat; k++) for (i = 0; i < nv; i++) for (j = q->pat[k][i]; j < q->pat[k][i + 1]; j++) { int v = q->pat[k][j]; adj[fill[i]++] = v; adj[fill[v]++] = i; }
	for (m = i = 0; i < nv; i++) {	/* sort, drop duplicates */
	    int lo = q->xadj[i], hi = fill[i], w, z;
	    for (w = lo + 1; w < hi; w++) { int c = adj[w]; for (z = w - 1; z >= lo && adj[z] > c; z--) adj[z + 1] = adj[z]; adj[z + 1] = c; }
	    q->xadj[i] = m;
	    for (w = lo; w < hi; w++) if (w == lo || adj[w] != adj[w - 1]) { int c = adj[w]; adj[m++] = c; }
	}
	q->xadj[nv] = m;
	/* where the entries of every pattern go */
	for (k = 0; k < q->npat; k++) {
	    int *ix = q->pat[k], first = ix[0], entries = ix[nv] - ix[0];
	    q->begin[k] = first; q->end[k] = ix[nv];
	    q->up[k] = (int *)malloc(((size_t)entries + 1) * sizeof(int));
	    q->lo[k] = (int *)malloc(((size_t)entries + 1) * sizeof(int));
	    if (!q->up[k] || !q->lo[k]) { free(cnt); free(adj); free(fill); return 0; }
	    for (i = 0; i < nv; i++) for (j = ix[i]; j < ix[i + 1]; j++) {
		int v = ix[j], w;
		for (w = q->xadj[i]; adj[w] != v; w++) ;
		q->up[k][j - first] = w;
		for (w = q->xadj[v]; adj[w] != i; w++) ;
		q->lo[k][j - first] = w;
	    }
	}
	q->lu = blu_analyze(nv, q->nsol, q->xadj, adj);
	free(cnt); free(adj); free(fill);
	if (!q->lu) return 0;
	/* a substitution costs about as much as 10 operations per factor entry: use the kept factor up to
	 * some 60 % of the cost of a new one */
	{
	    double flops, entries;
	    blu_info(q->lu, &flops, &entries, NULL);
	    q->most = (int)(0.6 * flops / (10.0 * entries));
	}
    }
    return 1;
}

/* solve every group; 1 = done, 0 = one could not be solved (the caller takes another solver for the whole system) */
static int block_lu_solve(int nv, int lnsol, int *lsol, double *wrkspc[])
{
    int g, bi, bj, i, j, ok = 1;
    double *b, *x;
    if (nv <= 0 || lnsol <= 0) return 1;
    if (!blocks_current(nv, lnsol, lsol) && !blocks_analyze(nv, lnsol, lsol)) { blocks_free(); return 0; }
    b = (double *)malloc((size_t)nv * lnsol * sizeof(double));
    x = (double *)malloc((size_t)nv * lnsol * sizeof(double));
    if (!b || !x) { free(b); free(x); return 0; }
    for (g = 0; g < blocks.ngroup && ok; g++) {
	struct group *q = &blocks.group[g];
	const int nb = q->nsol, nb2 = nb * nb;
	int kind, done = 0, k, from;
	double *D = blu_diag(q->lu), *E = blu_edge(q->lu);
	memset(D, 0, (size_t)nv * nb2 * sizeof(double));
	memset(E, 0, (size_t)q->xadj[nv] * nb2 * sizeof(double));
	/* in short runs over the entries: field by field over the whole mesh went through all blocks nb2 times */
	for (from = 0; from < nv; from += 128) {
	    const int to = from + 128 < nv ? from + 128 : nv;
	    for (bi = 0; bi < nb; bi++) for (bj = 0; bj < nb; bj++) {
		const double *v = a[q->sol[bi]][q->sol[bj]];
		if (q->patof[bi][bj] == -2) continue;
		for (i = from; i < to; i++) D[(size_t)i * nb2 + bi * nb + bj] = v[i];
	    }
	}
	for (k = 0; k < q->npat; k++) {
	    const int first = q->begin[k], last = q->end[k], *up = q->up[k], *lo = q->lo[k];
	    for (from = first; from < last; from += 128) {
		const int to = from + 128 < last ? from + 128 : last;
		for (bi = 0; bi < nb; bi++) for (bj = 0; bj < nb; bj++) {
		    const int at = bi * nb + bj, off = baoff[q->sol[bi]][q->sol[bj]];
		    const double *v = a[q->sol[bi]][q->sol[bj]];
		    if (q->patof[bi][bj] != k) continue;
		    for (j = from; j < to; j++) {
			E[(size_t)up[j - first] * nb2 + at] += v[j + off];
			E[(size_t)lo[j - first] * nb2 + at] += v[j];
		    }
		}
	    }
	}
	for (bi = 0; bi < nb; bi++) { const double *ri = rhs[q->sol[bi]]; for (i = 0; i < nv; i++) b[(size_t)i * nb + bi] = ri[i]; }
	/* the factor of the last Newton iteration (or time stage) first, a new one where that converges slowly */
	kind = solve_kind;
	if (q->factored && q->most >= 2) {
	    if (q->rest[kind] > 0) q->rest[kind]--;
	    else {
		done = blu_solve(q->lu, b, x, KEPT_ACCURACY, q->most);
		solver_kept[kind][done ? 0 : 1]++; solver_kept[kind][2] += done;
		if (done) q->pause[kind] = 0;
		else { q->pause[kind] = q->pause[kind] ? 2 * q->pause[kind] : 2; if (q->pause[kind] > 32) q->pause[kind] = 32; q->rest[kind] = q->pause[kind]; }
	    }
	}
	if (!done) {
	    q->factored = 0;
	    solver_factors++;
	    if (!blu_factor(q->lu)) q->factored = done = blu_solve(q->lu, b, x, GROUP_ACCURACY, BLU_MOST);
	}
	if (!done) {
	    /* this group alone goes to the general solver, the others need not pay for that */
	    solver_general++;
#ifdef SUPREM_FE_UMFPACK
	    if (umfpack_solve_blocks(nv, nb, q->sol, wrkspc, 1)) continue;
#endif
	    ok = 0; break;
	}
	for (bi = 0; bi < nb; bi++) { double *wi = wrkspc[q->sol[bi]]; for (i = 0; i < nv; i++) wi[i] = x[(size_t)i * nb + bi]; }
    }
    free(b); free(x);
    return ok;
}
/* SUPREM4_PROFILE: running totals of the block LU, per time stage and Newton iteration */
void solver_report(FILE *f)
{
    static const char *stage[] = { "TR", "BDF", "SS", "BE", "comparison" };
    int k;
    fprintf(f, "[profile-solver] new factors %ld; kept factor used/refused/substitutions", solver_factors);
    for (k = 0; k < SOLVE_KINDS; k++) if (solver_kept[k][0] + solver_kept[k][1])
	fprintf(f, " %s-%d %ld/%ld/%ld", stage[k / 4], k % 4 + 1, solver_kept[k][0], solver_kept[k][1], solver_kept[k][2]);
    fprintf(f, "\n");
}

static int block_lu_wanted(void)
{
    static int wanted = -1;
    if (wanted < 0) { const char *e = getenv("SUPREM4_DIFF_SOLVER"); wanted = !(e && (!strcmp(e, "umfpack") || !strcmp(e, "blklu"))); }
    return wanted;
}

/* TRUE when every solve goes to the block solver of blklu.c, which reads the pattern of do_symb() */
int solver_needs_pattern(void)
{
#ifdef SUPREM_FE_UMFPACK
    const char *e = getenv("SUPREM4_DIFF_SOLVER");
    return e && !strcmp(e, "blklu");
#else
    return 1;
#endif
}


/************************************************************************
 *									*
 *	solve_blocks( bunch of stuff ) - This routine operates on the	*
 *  blocks to solve the data.  It currently uses a gauss-seidel block	*
 *  method to get the results.  I hope to include an iccg method at the	*
 *  block level as well.						*
 *									*
 *  Original:	MEL	11/85						*
 *              LCC      6/90 (mxv_tri for 1-D. mxv_diag for B_DIAG.)   *
 *									*
 ************************************************************************/
solve_blocks( nv, sol, nsol, elim, il, l, loff, wrkspc, factor )
int nv;
int *sol;
int nsol;
int *elim;
int *il;
double *l;
int loff;
double *wrkspc[];
int factor;
{
    register int i, si, sj;
    register int bi, bj;
    int lsol[MAXIMP], lnsol;
    double *tmp;
    double *aij, *ri, *wi, *wj;

    if ( elim != NULL) {
	tmp = salloc(double, ia[nv]+aoff);

	/*for each block that can be eliminated painlessly*/
	for( lnsol = bi = 0; bi < nsol; bi++ ) {
	    if ( ! elim[bi] ) {
		lsol[lnsol++] = sol[bi];
	    }
	    else {
		si = sol[bi];

		/*zero the solution vector for each*/
		/*$dir no_recurrence*/
		dzero( wrkspc[si], nv );

		/*for each row we are solving*/
		for( bj = 0; bj < nsol; bj++ ) {
		    if ( bj == bi ) continue;
		    sj = sol[bj];

		    if ( blktype[sj][si] == B_NONE ) continue;

		    /*compute ajk = ajk - aji *ajk / aii*/
		    elim_blk_row( nv, nsol, sol, sj, si, tmp );
		}
	    }
	}
	free(tmp);
    }
    else {
	lnsol = nsol;
	for(i = 0; i < nsol; i++) lsol[i] = sol[i];
    }

    if ( lnsol > 0 ) {
	int done = 0;
	solver_calls++;
	if ( block_lu_wanted() ) {
	    done = block_lu_solve( nv, lnsol, lsol, wrkspc );
	}
#ifdef SUPREM_FE_UMFPACK
	if ( !done ) done = umfpack_solve_blocks( nv, lnsol, lsol, wrkspc, factor );
#endif
	if ( !done )
	{
	    int *own_il = NULL;
	    double *own_l = NULL;

	    if ( il == NULL ) {		/* do_symb() left the pattern out */
		loff = 20 * nv * lnsol;
		own_il = (int *)malloc( loff * sizeof(int) );
		(void)symfac( nv, lsol, lnsol, ia, aoff, &own_il, &loff );
		own_l = (double *)malloc( (own_il[lnsol*nv] + loff + 1) * sizeof(double) );
		il = own_il;  l = own_l;  factor = TRUE;
	    }

	    /*noactor anything that needs it*/
	    if ( factor )
		blkfac( nv, lnsol, lsol, il, l, loff );

	    /*solve the blocks appropriately*/
	    cg_block(nv, lnsol, lsol, il, loff, l, wrkspc, factor);
	    free( own_il );
	    free( own_l );
	}
    }


    if ( elim == NULL ) return;

    /*compute the value of the pre - eliminated variables*/
    for(bi = nsol-1; bi >= 0; bi--) {
	if ( elim && (elim[bi]) ) {
	    si = sol[bi];
	    ri = rhs[si];

	    /*for each row variable*/
	    for(bj = 0; bj < nsol; bj++) {
		if ( elim[bj] ) continue;
		sj = sol[bj];
		if (sj == si ) continue;

		if ( blktype[si][sj] != B_NONE ) {
		    /*$dir no_recurrence*/
		    aij = a[si][sj];
		    wj = wrkspc[sj];
#                   pragma ivdep
		    for( i = 0; i < nv; i++ ) ri[i] -= aij[i] * wj[i];
		}
	    }
	    /*$dir no_recurrence*/
	    wi = wrkspc[si];
	    for(i = 0; i < nv; i++) wi[i] = ri[i] / a[si][si][i];
	}
    }
}



elim_blk_row( nv, nsol, sol, sj, si, tmp )
int nv, nsol, *sol;
int sj, si;
double *tmp;
{
    register int tao, i, j, bk, sk;
    int *tia;
    register double *aji, *aii, *ajk, *aik;

    /*compute the multiplier term*/
    tia = bia[sj][si];
    tao = baoff[sj][si];

    /*compute aji / aii*/
    aji = a[sj][si];
    aii = a[si][si];
    switch( blktype[sj][si] ) {
    case B_NONE : return;


    case B_DIAG :
	for(i = 0; i < nv; i++) tmp[i] = aji[i] / aii[i];
	/*compute rhs(j) = rhs(j) - rhs(i) * aji / aii*/
	mxv_diag( nv, -1.0, tmp, rhs[si], rhs[sj] );
	break;

    case B_TRI :
#ifdef FOO
	for(i = 0,j=tia[0]; i < nv-1; i++,j++) {
	    tmp[i] = aji[i] / aii[i];
	    tmp[j] = aji[j] / aii[i];
	    tmp[j+tao] = aji[j+tao] / aii[tia[j]];
	}
	tmp[nv-1] = aji[nv-1] / aii[nv-1];
	/*compute rhs(j) = rhs(j) - rhs(i) * aji / aii*/
	mxv_tri( nv, tia, tao, -1.0, tmp, rhs[si], rhs[sj] );
	break;
#endif

    case B_BLCK :
	for(i = 0; i < nv; i++) {
	    tmp[i] = aji[i] / aii[i];
	    for(j = tia[i]; j < tia[i+1]; j++) {
		tmp[j] = aji[j] / aii[i];
		tmp[j+tao] = aji[j+tao] / aii[tia[j]];
	    }
	}
	/*compute rhs(j) = rhs(j) - rhs(i) * aji / aii*/
	mxv( nv, tia, tao, -1.0, tmp, rhs[si], rhs[sj] );
	break;
    }

    /*and each entry in the column*/
    for( bk = 0; bk < nsol; bk++) {
	sk = sol[bk];

	tia = bia[sj][si];
	tao = baoff[sj][si];

	/*a(j)(k) = a(j)(k) - tmp * a(i)(k)*/
	ajk = a[sj][sk];
	aik = a[si][sk];

	if ( blktype[si][sk] == B_NONE) continue;

	if (sk == si)
	    dzero( ajk, tia[nv] + tao );
	else {
	    switch( blktype[sj][si] ) {
	    case B_DIAG :
		for(i = 0; i < nv; i++,j++) ajk[i] -= tmp[i] * aik[i];
		break;
	    case B_TRI :
#ifdef FOO
		for(i = 0,j=tia[0]; i < nv; i++,j++) {
		    ajk[i] -= tmp[i] * aik[i];
		    ajk[j] -= tmp[j] * aik[i];
		    ajk[j+tao] -= tmp[j+tao] * aik[tia[j]];
		}
		break;
#endif
	    case B_BLCK :
		for(i = 0; i < nv; i++) {
		    ajk[i] -= tmp[i] * aik[i];
		    for(j = tia[i]; j < tia[i+1]; j++) {
			ajk[j] -= tmp[j] * aik[i];
			ajk[j+tao] -= tmp[j+tao] * aik[tia[j]];
		    }
		}
		break;
	    }
	}
    }
}

/************************************************************************
 *									*
 *	cg_block( nv, b_blk, ans ) - Thsi routine uses a 	*
 *  conjugate residual technique to solve the blocks.			*
 *									*
 *  Original:	MEL	4/85						*
 *									*
 ************************************************************************/
cg_block( nv, nsol, sol, il, loff, l, ans, initial )
int nv;		/*the number of variables*/
int nsol;
int *sol;
int *il;
int loff;
double *l;
double **ans;	/*the answer vector*/
int initial;
{
    register int i, j;
    register int si;
    register int str, curr, b;
    int count;
    double nm[MAXIMP], nm2=0.0, err;
    double maxnorm;
    double t, s;
    double alpha, beta[MAXBACK];
    double rap[MAXBACK], normap[MAXBACK];
    double numer[MAXBACK];

    if ( initial ) {
	/*compute an initial guess for the simulation*/
	for( nm2 = 0.0, i = 0; i < nsol; i++ ) {
	    si = sol[i];
	    /*$dir no_recurrence*/
	    for(j = 0; j < nv; j++) {
		ans[si][j] = rhs[si][j];
		nm2 += 1.0e-10 * rhs[si][j] * rhs[si][j];
	    }
	}
	nm2 = 1.0e5 * sqrt( nm2 );

	/*compute the inverse of the rhs and ax*/
	app_inv( nv, nsol, sol, il, loff, l, ans, r );

	/*compute initial directions and and residual*/
	err = 0.0;
	for(i = 0; i < nsol; i++) {
	    si = sol[i];
	    /*$dir no_recurrence*/
	    for(j = 0; j < nv; j++) {
		p[0][si][j] = r[si][j] = rhs[si][j] - r[si][j];
		err += r[si][j] * r[si][j];
	    }
	}
	err = sqrt(err);
	if ( err > nm2 ) {
	    /* (2026-12-02) the preconditioned guess is worse than the threshold: it was returned as
	     * the answer without iterating.  Restart from zero and iterate. */
	    for(err = 0.0, i = 0; i < nsol; i++) {
		si = sol[i];
		for(j = 0; j < nv; j++) {
		    ans[si][j] = 0.0;
		    p[0][si][j] = r[si][j] = rhs[si][j];
		    err += rhs[si][j] * rhs[si][j];
		}
	    }
	    err = sqrt(err);
	}
    }
    else {
	for(nm2 = 0.0, i = 0; i < nsol; i++) {
	    si = sol[i];

	    /*$dir no_recurrence*/
	    for(j = 0; j < nv; j++) {
		ans[si][j] = 0.0;
		p[0][si][j] = r[si][j] = rhs[si][j];
		nm2 += rhs[si][j] * rhs[si][j];
	    }
	}
	nm2 = sqrt(nm2);
    }

    /*compute ap*/
    bigmxv( nsol, sol, nv, p[0], ap[0] );

    count=str=curr=0;
    while ( count < methdata.blkitlim ) {

	/*figure out which backing vector we are calculating*/
	str = curr + 1;
	if ( str == methdata.back ) str = 0;

	/*compute an alpha factor*/
	for(normap[curr] = rap[curr] = 0.0, i = 0; i < nsol; i++) {
	    si = sol[i];
	    alpha_body( nv, ap[curr][si], r[si], &t, &s );
	    normap[curr] += t;
	    rap[curr] += s;
	}

	if ( normap[curr] == 0.0 ) return;
	alpha = rap[curr] / normap[curr];

	/*calculate new answer value and residuals*/
	for(maxnorm = 0.0, i = 0; i < nsol; i++)  {
	    si = sol[i];
#ifdef FORTRAN_VECTOR
	    UPDATE_BODY(&nv, &alpha, ans[si], p[curr][si], ap[curr][si],
			      qinvr[si], r[si], &t);
#else
	    update_body(nv, alpha, ans[si], p[curr][si], ap[curr][si],
			      qinvr[si], r[si], &t);
#endif
	    maxnorm += t;
	    nm[si] = sqrt( t );
	}
	maxnorm = sqrt(maxnorm);

	if ( verbose >= V_BARF)
	    printf("iteration %d error %e\n", count, maxnorm);

	if ( (maxnorm < (nm2*1.0e-8)) || (maxnorm < 1.0e-4)) return;

	/*compute qinvr*/
	app_inv( nv, nsol, sol, il, loff, l, qinvr, aqinvr );

	/*now calculate beta*/
	for(b = 0; b <= curr; b++ ) {
	    numer[b] = 0.0;
	    for(i = 0; i < nsol; i++) {
		si = sol[i];
		beta_calc( nv, aqinvr[si], ap[b][si], &t );
		numer[b] += t;
	    }
	    beta[b] = - numer[b] / normap[b];
	}

	/*update the current direction vectors*/
	for(i = 0; i < nsol; i++) {
	    si = sol[i];
	    upd_p( nv, p[str][si], p[curr][si], qinvr[si],
		       ap[str][si], ap[curr][si], aqinvr[si],  beta[curr] );
	}

	for(b = 0; b < curr; b++) {
	    for( i = 0; i < nsol; i++ ) {
		si = sol[i];
		hist_upd( nv, p[str][si], p[b][si], ap[str][si], ap[b][si], beta[b] );
	    }
	}
	count++;
	curr = str;
    }
}





alpha_body( nv, ap, r, normap, rap)
int nv;
double *ap, *r;
double *normap, *rap;
{
    register int j;
    double t1, t2;

    t1 = t2 = 0.0;
    /*$dir no_recurrence*/
    for(j = 0; j < nv; j++) {
	t1 += ap[j] * ap[j];
	t2 += ap[j] * r[j];
    }
    *normap = t1;
    *rap = t2;
}


update_body(nv, alpha, ans, p, ap, qinvr, r, nm)
int nv;
double alpha, *ans, *p, *ap, *qinvr, *r, *nm;
{
    register int j;
    double t3;

    t3 = 0.0;

    /*$dir no_recurrence*/
    for(j = 0; j < nv; j++) {
	ans[j] += alpha * p[j];
	r[j] -= alpha * ap[j];
	qinvr[j] = r[j];
	t3 += r[j] * r[j];
    }
    *nm = t3;
}


beta_calc(nv, aqinvr, ap, norm)
int nv;
double *aqinvr, *ap;
double *norm;
{
    register int j;
    double t;

    t = 0.0;
    /*$dir no_recurrence*/
    for(j = 0; j < nv; j++) {
	t += aqinvr[j] * ap[j];
    }
    *norm = t;
}


upd_p( nv, p1, p2, qinvr, ap1, ap2, aqinvr, beta )
int nv;
double *p1, *p2, *qinvr;
double *ap1, *ap2, *aqinvr;
double beta;
{
    register int j;

    /*$dir no_recurrence*/
#   pragma ivdep
    for(j = 0; j < nv; j++) {
	p1[j]  =  qinvr[j] + beta * p2[j];
	ap1[j] = aqinvr[j] + beta * ap2[j];
    }
}


hist_upd( nv, p1, p2, ap1, ap2, beta )
int nv;
double *p1, *p2, *ap1, *ap2;
double beta;
{
    register int j;

    /*$dir no_recurrence*/
#   pragma ivdep
    for(j = 0; j < nv; j++) {
	p1[j] +=  beta * p2[j];
	ap1[j] += beta * ap2[j];
    }
}



