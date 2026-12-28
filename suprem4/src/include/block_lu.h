#ifndef BLOCK_LU_H
#define BLOCK_LU_H
/* Sparse LU of a matrix of nv x nv blocks with a symmetric block pattern (diffusion solve; math/block_lu.c). */
struct blu;
#define BLU_MAX_NB 64
/* analysis for the block pattern: xadj/adj = neighbours of every node, both directions, without the node itself */
struct blu *blu_analyze(int nv, int nb, const int *xadj, const int *adj);
void blu_free(struct blu *b);
/* the blocks the caller fills before blu_factor: row bi, column bj of block (i,j) at [bi * nb + bj].
 * blu_diag(b)[i nb nb ..] = (i,i); blu_edge(b)[slot nb nb ..] = (i, adj[slot]) */
double *blu_diag(struct blu *b);
double *blu_edge(struct blu *b);
void blu_clear(struct blu *b);	/* all blocks to zero */
/* 0 = factored; 1 = not usable (an empty row or column, or values that are not finite) */
int blu_factor(struct blu *b);
/* x = A^-1 rhs (node-interleaved vectors) for the present entries, with the factor of the same or of earlier ones, to
 * the componentwise backward error `accuracy`: the number of substitutions it took, at most `most` (<= BLU_MOST);
 * 0 = the accuracy was not reached */
#define BLU_MOST 24
int blu_solve(struct blu *b, const double *rhs, double *x, double accuracy, int most);
void blu_info(const struct blu *b, double *flops, double *factor_entries, int *supernodes);
#endif
