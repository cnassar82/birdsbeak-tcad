/* Dense kernels of block_lu.c, included once per instruction set.
 * BLU_FN(name) names the variant, BLU_TARGET is its function attribute.
 * All matrices are column-major, of type real; vec is a GCC vector of LANES of them. */

/* C(m x n) -= A(m x k) * B'(n x k): column j of the product uses row j of B */
BLU_TARGET static void BLU_FN(gemm_nt)(int m, int n, int k, const real *A, int lda, const real *B, int ldb,
                                       real *C, int ldc)
{
    int i0, j, p, q;
    /* rows in slices that keep A's slice in the first-level cache */
    int slice = k > 0 ? 768 * LANES / k / (3 * LANES) * (3 * LANES) : m;
    if (slice < 3 * LANES) slice = 3 * LANES;
    for (i0 = 0; i0 < m; i0 += slice) {
	int mm = m - i0 < slice ? m - i0 : slice;
	const real *As = A + i0;
	real *Cs = C + i0;
	for (j = 0; j + 4 <= n; j += 4) {
	    const real *b = B + j;
	    real *c0 = Cs + (size_t)j * ldc, *c1 = c0 + ldc, *c2 = c1 + ldc, *c3 = c2 + ldc;
	    int i = 0;
	    for (; i + 3 * LANES <= mm; i += 3 * LANES) {
		vec r0 = LOADU(c0 + i), r1 = LOADU(c0 + i + LANES), r2 = LOADU(c0 + i + 2 * LANES);
		vec s0 = LOADU(c1 + i), s1 = LOADU(c1 + i + LANES), s2 = LOADU(c1 + i + 2 * LANES);
		vec t0 = LOADU(c2 + i), t1 = LOADU(c2 + i + LANES), t2 = LOADU(c2 + i + 2 * LANES);
		vec u0 = LOADU(c3 + i), u1 = LOADU(c3 + i + LANES), u2 = LOADU(c3 + i + 2 * LANES);
		const real *a = As + i, *bb = b;
		for (p = 0; p < k; p++, a += lda, bb += ldb) {
		    vec a0 = LOADU(a), a1 = LOADU(a + LANES), a2 = LOADU(a + 2 * LANES), x;
		    x = SPLAT(bb[0]); r0 -= a0 * x; r1 -= a1 * x; r2 -= a2 * x;
		    x = SPLAT(bb[1]); s0 -= a0 * x; s1 -= a1 * x; s2 -= a2 * x;
		    x = SPLAT(bb[2]); t0 -= a0 * x; t1 -= a1 * x; t2 -= a2 * x;
		    x = SPLAT(bb[3]); u0 -= a0 * x; u1 -= a1 * x; u2 -= a2 * x;
		}
		STOREU(c0 + i, r0); STOREU(c0 + i + LANES, r1); STOREU(c0 + i + 2 * LANES, r2);
		STOREU(c1 + i, s0); STOREU(c1 + i + LANES, s1); STOREU(c1 + i + 2 * LANES, s2);
		STOREU(c2 + i, t0); STOREU(c2 + i + LANES, t1); STOREU(c2 + i + 2 * LANES, t2);
		STOREU(c3 + i, u0); STOREU(c3 + i + LANES, u1); STOREU(c3 + i + 2 * LANES, u2);
	    }
	    for (; i + LANES <= mm; i += LANES) {
		vec r0 = LOADU(c0 + i), s0 = LOADU(c1 + i), t0 = LOADU(c2 + i), u0 = LOADU(c3 + i);
		const real *a = As + i, *bb = b;
		for (p = 0; p < k; p++, a += lda, bb += ldb) {
		    vec a0 = LOADU(a);
		    r0 -= a0 * SPLAT(bb[0]); s0 -= a0 * SPLAT(bb[1]); t0 -= a0 * SPLAT(bb[2]); u0 -= a0 * SPLAT(bb[3]);
		}
		STOREU(c0 + i, r0); STOREU(c1 + i, s0); STOREU(c2 + i, t0); STOREU(c3 + i, u0);
	    }
	    for (; i < mm; i++) {
		real r0 = c0[i], s0 = c1[i], t0 = c2[i], u0 = c3[i];
		const real *a = As + i, *bb = b;
		for (p = 0; p < k; p++, a += lda, bb += ldb) {
		    real a0 = *a;
		    r0 -= a0 * bb[0]; s0 -= a0 * bb[1]; t0 -= a0 * bb[2]; u0 -= a0 * bb[3];
		}
		c0[i] = r0; c1[i] = s0; c2[i] = t0; c3[i] = u0;
	    }
	}
	for (; j < n; j++) {
	    real *c0 = Cs + (size_t)j * ldc;
	    for (p = 0; p < k; p++) {
		const real *a = As + (size_t)p * lda;
		real x = B[j + (size_t)p * ldb];
		vec xv = SPLAT(x);
		for (q = 0; q + LANES <= mm; q += LANES) STOREU(c0 + q, LOADU(c0 + q) - LOADU(a + q) * xv);
		for (; q < mm; q++) c0[q] -= a[q] * x;
	    }
	}
    }
}

/* y(m) -= A(m x k) * x(k) */
BLU_TARGET static void BLU_FN(gemv_n)(int m, int k, const real *A, int lda, const real *x, real *y)
{
    int p = 0, i;
    for (; p + 4 <= k; p += 4) {
	const real *a0 = A + (size_t)p * lda, *a1 = a0 + lda, *a2 = a1 + lda, *a3 = a2 + lda;
	real x0 = x[p], x1 = x[p + 1], x2 = x[p + 2], x3 = x[p + 3];
	vec v0 = SPLAT(x0), v1 = SPLAT(x1), v2 = SPLAT(x2), v3 = SPLAT(x3);
	for (i = 0; i + LANES <= m; i += LANES)
	    STOREU(y + i, LOADU(y + i) - LOADU(a0 + i) * v0 - LOADU(a1 + i) * v1 - LOADU(a2 + i) * v2 - LOADU(a3 + i) * v3);
	for (; i < m; i++) y[i] -= a0[i] * x0 + a1[i] * x1 + a2[i] * x2 + a3[i] * x3;
    }
    for (; p < k; p++) {
	const real *a0 = A + (size_t)p * lda;
	real x0 = x[p];
	for (i = 0; i < m; i++) y[i] -= a0[i] * x0;
    }
}

/* y(k) -= A'(k x m) * x(m), A is m x k */
BLU_TARGET static void BLU_FN(gemv_t)(int m, int k, const real *A, int lda, const real *x, real *y)
{
    int p = 0, i;
    for (; p + 4 <= k; p += 4) {
	const real *a0 = A + (size_t)p * lda, *a1 = a0 + lda, *a2 = a1 + lda, *a3 = a2 + lda;
	vec s0 = SPLAT(0.0), s1 = s0, s2 = s0, s3 = s0;
	real t0, t1, t2, t3;
	for (i = 0; i + LANES <= m; i += LANES) {
	    vec v = LOADU(x + i);
	    s0 += LOADU(a0 + i) * v; s1 += LOADU(a1 + i) * v; s2 += LOADU(a2 + i) * v; s3 += LOADU(a3 + i) * v;
	}
	t0 = SUM(s0); t1 = SUM(s1);
	t2 = SUM(s2); t3 = SUM(s3);
	for (; i < m; i++) { t0 += a0[i] * x[i]; t1 += a1[i] * x[i]; t2 += a2[i] * x[i]; t3 += a3[i] * x[i]; }
	y[p] -= t0; y[p + 1] -= t1; y[p + 2] -= t2; y[p + 3] -= t3;
    }
    for (; p < k; p++) {
	const real *a0 = A + (size_t)p * lda;
	real t0 = 0.0;
	for (i = 0; i < m; i++) t0 += a0[i] * x[i];
	y[p] -= t0;
    }
}

/* X(m x k) := X * T^-1, T(k x k) upper triangular: T(p,j) = t[p + j ldt], or its transpose storage t[j + p ldt]
 * (trans); unit: the diagonal is 1, otherwise dinv[] holds the reciprocal diagonal. */
BLU_TARGET static void BLU_FN(trsm_right_upper)(int m, int k, const real *t, int ldt, int trans, int unit,
                                                const real *dinv, real *X, int ldx)
{
    enum { NB = 8 };
    int j0, j, p, i;
    real b[NB * 1024];
    for (j0 = 0; j0 < k; j0 += NB) {
	int jb = k - j0 < NB ? k - j0 : NB, rest = k - j0 - jb;
	for (j = j0; j < j0 + jb; j++) {
	    real *xj = X + (size_t)j * ldx;
	    for (p = j0; p < j; p++) {
		const real *xp = X + (size_t)p * ldx;
		real u = trans ? t[j + (size_t)p * ldt] : t[p + (size_t)j * ldt];
		vec uv = SPLAT(u);
		for (i = 0; i + LANES <= m; i += LANES) STOREU(xj + i, LOADU(xj + i) - LOADU(xp + i) * uv);
		for (; i < m; i++) xj[i] -= xp[i] * u;
	    }
	    if (!unit) {
		real d = dinv[j];
		for (i = 0; i < m; i++) xj[i] *= d;
	    }
	}
	/* X2 -= X1 * T12; gemm_nt wants T12' (rest x jb) */
	if (rest > 0) {
	    if (trans)
		BLU_FN(gemm_nt)(m, rest, jb, X + (size_t)j0 * ldx, ldx, t + (j0 + jb) + (size_t)j0 * ldt, ldt,
				X + (size_t)(j0 + jb) * ldx, ldx);
	    else {
		int r0, rr;
		for (r0 = 0; r0 < rest; r0 += 1024) {
		    rr = rest - r0 < 1024 ? rest - r0 : 1024;
		    for (p = 0; p < jb; p++)
			for (j = 0; j < rr; j++) b[j + (size_t)p * rr] = t[(j0 + p) + (size_t)(j0 + jb + r0 + j) * ldt];
		    BLU_FN(gemm_nt)(m, rr, jb, X + (size_t)j0 * ldx, ldx, b, rr, X + (size_t)(j0 + jb + r0) * ldx, ldx);
		}
	    }
	}
    }
}

/* LU of the k x k block at A with row exchanges inside the block.  piv[j]: the row exchanged with j.
 * A column without a pivot above BLU_TINY (the matrix is equilibrated: entries of order 1) is left out: its unknown is
 * taken as 0 and its equation dropped.  Returns the number of those, or -1 for a value that is not finite. */
BLU_TARGET static int BLU_FN(getrf)(int k, real *A, int lda, int *piv, real *dinv)
{
    enum { NB = 8 };
    int j0, j, p, i, q, dropped = 0;
    real b[NB * 1024];
    for (j0 = 0; j0 < k; j0 += NB) {
	int jb = k - j0 < NB ? k - j0 : NB, je = j0 + jb;
	for (j = j0; j < je; j++) {
	    real *aj = A + (size_t)j * lda, best = -1.0;
	    /* column j: apply the columns of this panel to its left */
	    for (p = j0; p < j; p++) {
		const real *ap = A + (size_t)p * lda;
		real u = aj[p];
		if (u != 0.0) for (i = p + 1; i < k; i++) aj[i] -= ap[i] * u;
	    }
	    for (q = j, i = j; i < k; i++) {
		real v = fabs(aj[i]);
		if (!(v <= 1e30)) return -1;
		if (v > best) { best = v; q = i; }
	    }
	    /* prefer the diagonal: it keeps the ordering's symmetry and costs no exchange */
	    if (fabs(aj[j]) >= 0.1 * best) { q = j; best = fabs(aj[j]); }
	    if (!(best > BLU_TINY)) {
		piv[j] = j; dinv[j] = 0.0; dropped++;
		for (i = j + 1; i < k; i++) aj[i] = 0.0;
		continue;
	    }
	    piv[j] = q;
	    if (q != j) for (p = 0; p < k; p++) {
		real *ap = A + (size_t)p * lda, s = ap[j];
		ap[j] = ap[q]; ap[q] = s;
	    }
	    dinv[j] = 1.0 / aj[j];
	    for (i = j + 1; i < k; i++) aj[i] *= dinv[j];
	}
	if (je < k) {
	    /* block row: U12 = L11^-1 A12, then the trailing update */
	    for (j = je; j < k; j++) {
		real *aj = A + (size_t)j * lda;
		for (p = j0; p < je; p++) {
		    const real *ap = A + (size_t)p * lda;
		    real u = aj[p];
		    for (i = p + 1; i < je; i++) aj[i] -= ap[i] * u;
		}
	    }
	    {
		int n = k - je, r0, rr;
		for (r0 = 0; r0 < n; r0 += 1024) {
		    rr = n - r0 < 1024 ? n - r0 : 1024;
		    for (p = 0; p < jb; p++)
			for (j = 0; j < rr; j++) b[j + (size_t)p * rr] = A[(j0 + p) + (size_t)(je + r0 + j) * lda];
		    BLU_FN(gemm_nt)(n, rr, jb, A + je + (size_t)j0 * lda, lda, b, rr, A + je + (size_t)(je + r0) * lda, lda);
		}
	    }
	}
    }
    return dropped;
}

/* partial factorization of one front: pivot block + L21 (panel P, m x k), U12' (r x k) and the Schur block S (r x r) */
BLU_TARGET static int BLU_FN(front)(int k, int r, real *P, int ldp, real *Ut, int ldu, real *S, int lds,
                                    int *piv, real *dinv)
{
    int j, p, i, k0;
    int dropped = BLU_FN(getrf)(k, P, ldp, piv, dinv);
    if (dropped < 0 || r <= 0) return dropped;
    for (j = 0; j < k; j++) if ((p = piv[j]) != j) {
	real *a = Ut + (size_t)j * ldu, *b = Ut + (size_t)p * ldu;
	for (i = 0; i < r; i++) { real s = a[i]; a[i] = b[i]; b[i] = s; }
    }
    BLU_FN(trsm_right_upper)(r, k, P, ldp, 0, 0, dinv, P + k, ldp);
    BLU_FN(trsm_right_upper)(r, k, P, ldp, 1, 1, dinv, Ut, ldu);
    for (k0 = 0; k0 < k; k0 += 32) {
	int kk = k - k0 < 32 ? k - k0 : 32;
	BLU_FN(gemm_nt)(r, r, kk, P + k + (size_t)k0 * ldp, ldp, Ut + (size_t)k0 * ldu, ldu, S, lds);
    }
    return dropped;
}
