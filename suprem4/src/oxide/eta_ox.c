/* eta_ox.c - diffuse-interface oxidation (method eta), experimental.
 *
 * C. Hollauer, "Modeling of Thermal Oxidation and Stress Effects", TU Wien 2007, Ch. 3 and 7.  Oxidant diffusion,
 * reaction and volume expansion happen together in a reaction layer, described by the silicon fraction eta
 * (1 silicon, 0 oxide):
 *      div(D grad C) = k(eta) C,   k = eta kmax                  (3.2), (3.4)
 *      d eta/dt = - k(eta) C / (lambda N1)                       (3.5); lambda = alpha of oxide /silicon
 *      visco-elastic displacements driven by the added volume    (3.7), (3.34) - (3.37), (7.11) - (7.12)
 *      D, k fall with pressure, exp(-p V / kT) for p > 0         (7.1), (7.2); V = Vd, Vr of the oxide card
 *      beyond the thesis: the oxide's viscosity falls with shear stress if Vc is given, as in the viscous model
 *      two mechanical solves per step, the second with the expansion strain directed along the strain the first one
 *      found, s_i = eps_i / sum eps_i                            (7.14) - (7.18)
 *
 * What differs from the thesis:
 *  - kmax and the diffusivity in the layer are not fitted.  They follow from SUPREM's own linear and parabolic rates:
 *    for a steadily moving layer the equations above reduce to quadratures (wave_ratio), which give the kmax and a that
 *    make the layer consume silicon at exactly ks C.  In the layer 1/D = 1/D0 + eta/a.
 *  - The second mechanical solve takes its directions from the strain the new volume causes, not the total strain.
 *  - The equations are solved on a mesh of this module, made from SUPREM's by bisection, fine where the layer will pass
 *    and moving with the material.  SUPREM's sharp interface follows the line eta = 0.5; dopants, segregation, defect
 *    injection and the geometry core work on SUPREM's mesh as with the other oxide models.
 *
 * Polysilicon oxidizes like silicon, with the rate the compress model gives it, and moves with the oxide under it.
 *
 * Limits: 2D structures; layer.width should stay below a quarter of the thinnest oxide between poly and silicon; stresses start from zero at every
 * diffuse card without `continue`; no nitride intrinsic or thermal stress.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <suitesparse/umfpack.h>
#include "global.h"
#include "constant.h"
#include "geom.h"
#include "impurity.h"
#include "material.h"
#include "diffuse.h"
#include "dbaccess.h"

#define OX_N1(S) impur[S].constant[SiO2][0][0]
#define ERG 1.6022e-12
enum { GASC = 1, FIXX = 2, FIXY = 4 };

double eta_width = 5e-7;        /* layer.width: scale of the reaction layer, cm */
double eta_hw = 1.0;            /* layer.mesh: element size over layer width */
int eta_iso = 0;                /* iso.strain: one solve with the same expansion in all directions */
static double card_end = 0;     /* total time at the end of the diffuse card */

struct emesh {
    int n, ne, *t, *mat;                /* t: 3 nodes per element */
    double *x, *y, *eta, *c;            /* nodes: position (cm), silicon fraction, oxidant (cm-3) */
    double *ref;                        /* element area as silicon, cm2 */
    double *p, *dx, *dy, *dxy;          /* element pressure and deviator, dyn/cm2 */
    double *soft;                       /* viscosity over its low-stress value, last step */
    unsigned char *bc;
};
static struct emesh cur, tri_al;        /* accepted state at time t_cur; state one step further */
static double t_cur, dt_trial;
static int have = 0, n_built = 0;

/* interface points and edges of SUPREM's mesh, exposed oxide edges */
struct iface {
    int n, *ox, *si, *pt, *mt;          /* interface points: oxide node, silicon or poly node, point, Si or Poly */
    double *x, *y, *nx, *ny, *gas, *ks, *vel;   /* unit normal into silicon, distance to the gas, rates */
    int ns; double *seg;                /* interface edges x0 y0 x1 y1 */
    int ng; double *sg;                 /* exposed oxide edges */
};
static struct iface itf;

static void *grab(size_t n, size_t s) { void *q = calloc(n ? n : 1, s); if (!q) panic("eta oxidation: out of memory"); return q; }

/* ---- reaction layer theory ------------------------------------------------------------------------------------- */

static double lam;      /* volume ratio oxide / silicon */
/* consumption rate of the steady layer over ks, for kmax = ks/w, 1/D = 1/D0 + eta/(al ks w), e = ks w / D0.
 * In the moving frame d eta/ds = eta kmax c / J and D dc/ds = -(1 - eta) J(...), so c dc = -J (1-eta)/(D eta kmax) d eta */
static double wave_ratio(double al, double e)
{
    enum { M = 1200 };
    static double q[2*M+1]; static int set = 0;
    double c2 = 0, ds = 0, f0, f1, c1 = 0, g0 = 0, g1; int i;
    if (!set) {
        for (i = 0; i <= M; i++) { q[i] = 1e-9 * pow(0.5e9, i / (double)M); q[2*M-i] = 1 - q[i]; }
        set = 1;
    }
    /* from eta = 1 (c = 0) down to 1e-9 */
    f0 = (1 - q[2*M]) * (e / q[2*M] + 1 / al);
    for (i = 2*M - 1; i >= 0; i--) {
        double j = 1 + (lam - 1) * (1 - q[i]);
        f1 = j * (1 - q[i]) * (e / q[i] + 1 / al);
        c2 += (f0 + f1) * (q[i+1] - q[i]);      /* c^2 = 2 int f */
        f0 = f1; c1 = sqrt(c2);
        g1 = j / (q[i] * c1);
        if (i < M) ds += 0.5 * (g0 + g1) * (q[i+1] - q[i]);
        g0 = g1;
    }
    return 1 / (c1 - e * ds);
}

/* al(e): table over log e */
#define NTAB 48
static double tab_e[NTAB], tab_al[NTAB]; static int ntab = 0;
static void wave_table(void)
{
    static double made = 0; int i, k;
    if (made == lam) return;
    made = lam; ntab = 0;
    for (i = 0; i < NTAB; i++) {
        double e = 1e-5 * pow(10, 5.3 * i / (NTAB - 1)), lo = -8, hi = 12, z = 1 + 2 * (lam - 1) / 3;
        if (wave_ratio(z * exp(hi), e) < 1) break;      /* the oxide alone resists more than the layer may */
        for (k = 0; k < 45; k++) { double m = 0.5 * (lo + hi); if (wave_ratio(z * exp(m), e) < 1) lo = m; else hi = m; }
        tab_e[ntab] = log(e); tab_al[ntab++] = log(z) + 0.5 * (lo + hi);
    }
    if (ntab < 4) panic("eta oxidation: no steady reaction layer");
}

/* kmax (1/s) and layer diffusivity a (cm2/s) for the surface rate ks (cm/s) */
static void layer_rates(double ks, double d0, double *km, double *aa)
{
    double w = eta_width, le; int i;
    if (ks <= 0) { *km = 0; *aa = d0; return; }
    if (ks * w / d0 > exp(tab_e[ntab-1])) w = exp(tab_e[ntab-1]) * d0 / ks;
    le = log(ks * w / d0);
    if (le < tab_e[0]) le = tab_e[0];
    for (i = 0; i < ntab - 2 && tab_e[i+1] < le; i++);
    le = tab_al[i] + (tab_al[i+1] - tab_al[i]) * (le - tab_e[i]) / (tab_e[i+1] - tab_e[i]);
    *km = ks / w; *aa = exp(le) * ks * w;
}

/* ---- geometry helpers ------------------------------------------------------------------------------------------ */

static double seg_dist(const double *s, double x, double y)
{
    double vx = s[2] - s[0], vy = s[3] - s[1], l = vx*vx + vy*vy, u = l > 0 ? ((x - s[0])*vx + (y - s[1])*vy) / l : 0;
    if (u < 0) u = 0; if (u > 1) u = 1;
    return hypot(x - s[0] - u*vx, y - s[1] - u*vy);
}
static double set_dist(int n, const double *s, double x, double y)
{
    double b = 1e30; int i;
    for (i = 0; i < n; i++) { double d = seg_dist(s + 4*i, x, y); if (d < b) b = d; }
    return b;
}
static double area2(const struct emesh *m, int e)
{
    const int *t = m->t + 3*e;
    return (m->x[t[1]] - m->x[t[0]]) * (m->y[t[2]] - m->y[t[0]]) - (m->x[t[2]] - m->x[t[0]]) * (m->y[t[1]] - m->y[t[0]]);
}
static double eta_el(const struct emesh *m, int e) { const int *t = m->t + 3*e; return (m->eta[t[0]] + m->eta[t[1]] + m->eta[t[2]]) / 3; }
static double swell(double eta) { return 1 + (lam - 1) * (1 - eta); }
static int semi(int mat) { return mat == Si || mat == Poly; }
static int reacts(int mat) { return semi(mat) || mat == SiO2; }

static void mesh_free(struct emesh *m)
{
    free(m->t); free(m->mat); free(m->x); free(m->y); free(m->eta); free(m->c); free(m->ref);
    free(m->p); free(m->dx); free(m->dy); free(m->dxy); free(m->soft); free(m->bc);
    memset(m, 0, sizeof *m);
}
static void mesh_copy(struct emesh *d, const struct emesh *s)
{
    mesh_free(d);
    d->n = s->n; d->ne = s->ne;
#define CP(f, k) d->f = grab(k, sizeof *d->f); memcpy(d->f, s->f, (size_t)(k) * sizeof *d->f)
    CP(t, 3*s->ne); CP(mat, s->ne); CP(x, s->n); CP(y, s->n); CP(eta, s->n); CP(c, s->n); CP(ref, s->ne);
    CP(p, s->ne); CP(dx, s->ne); CP(dy, s->ne); CP(dxy, s->ne); CP(soft, s->ne); CP(bc, s->n);
#undef CP
}

/* element of m around (x, y) and the weights of its nodes; outside: the nearest element, weights clipped */
static int locate(const struct emesh *m, double x, double y, double *w)
{
    static int last = 0;
    int e, k, best = -1; double bw[3], worst = -1e30;
    for (k = 0; k <= m->ne; k++) {
        const int *t; double a, l[3], mn;
        e = k == 0 ? (last < m->ne ? last : 0) : k - 1;
        t = m->t + 3*e;
        if (k) {        /* bounding box */
            double x0 = fmin(m->x[t[0]], fmin(m->x[t[1]], m->x[t[2]])), x1 = fmax(m->x[t[0]], fmax(m->x[t[1]], m->x[t[2]]));
            double y0 = fmin(m->y[t[0]], fmin(m->y[t[1]], m->y[t[2]])), y1 = fmax(m->y[t[0]], fmax(m->y[t[1]], m->y[t[2]]));
            if (x < x0 - 1e-8 || x > x1 + 1e-8 || y < y0 - 1e-8 || y > y1 + 1e-8) continue;
        }
        a = area2(m, e);
        l[0] = ((m->x[t[1]] - x) * (m->y[t[2]] - y) - (m->x[t[2]] - x) * (m->y[t[1]] - y)) / a;
        l[1] = ((m->x[t[2]] - x) * (m->y[t[0]] - y) - (m->x[t[0]] - x) * (m->y[t[2]] - y)) / a;
        l[2] = 1 - l[0] - l[1];
        mn = fmin(l[0], fmin(l[1], l[2]));
        if (mn > worst) { worst = mn; best = e; bw[0] = l[0]; bw[1] = l[1]; bw[2] = l[2]; if (mn >= -1e-9) break; }
    }
    if (best < 0 || worst < -0.5) {     /* outside every box: nearest node */
        double d = 1e30; int i, near_ = 0;
        for (i = 0; i < m->n; i++) { double q = hypot(m->x[i] - x, m->y[i] - y); if (q < d) { d = q; near_ = i; } }
        for (e = 0; e < m->ne; e++) for (k = 0; k < 3; k++) if (m->t[3*e+k] == near_) { w[0] = w[1] = w[2] = 0; w[k] = 1; return e; }
        return -1;
    }
    last = best;
    { double s = 0; for (k = 0; k < 3; k++) { w[k] = bw[k] < 0 ? 0 : bw[k]; s += w[k]; } for (k = 0; k < 3; k++) w[k] /= s; }
    return best;
}

/* ---- the interface as SUPREM has it ---------------------------------------------------------------------------- */

static void iface_free(void)
{
    free(itf.ox); free(itf.si); free(itf.pt); free(itf.mt); free(itf.x); free(itf.y); free(itf.nx); free(itf.ny); free(itf.gas);
    free(itf.ks); free(itf.vel); free(itf.seg); free(itf.sg);
    memset(&itf, 0, sizeof itf);
}

static void read_interface(float temp)
{
    int e, s, i, sp = gas_type; double cs, d0, kt = kb * temp;
    float Orr(), Ovel(), Oss(); double Odiff_coeff();
    iface_free();
    itf.seg = grab(4 * 3 * ne, sizeof(double)); itf.sg = grab(4 * 3 * ne, sizeof(double));
    for (e = 0; e < ne; e++) {
        int m, k;
        if (dead_tri(e)) continue;
        m = mat_reg(reg_tri(e));
        for (s = 0; s < 3; s++) {
            int q = tri[e]->nb[s]; double *g;
            if (semi(m) && q >= 0 && mat_reg(reg_tri(q)) == SiO2) g = itf.seg + 4 * itf.ns++;
            else if (m == SiO2 && q == EXPOSED) g = itf.sg + 4 * itf.ng++;
            else continue;
            for (k = 0; k < 2; k++) {
                int pp = pt_nd(vert_tri(e, (s + 1 + k) % 3));
                g[2*k] = xcord(pp); g[2*k+1] = ycord(pp);
            }
        }
    }
    itf.ox = grab(nn, sizeof(int)); itf.si = grab(nn, sizeof(int)); itf.pt = grab(nn, sizeof(int)); itf.mt = grab(nn, sizeof(int));
    itf.x = grab(nn, sizeof(double)); itf.y = grab(nn, sizeof(double)); itf.nx = grab(nn, sizeof(double)); itf.ny = grab(nn, sizeof(double));
    itf.gas = grab(nn, sizeof(double)); itf.ks = grab(nn, sizeof(double)); itf.vel = grab(nn, sizeof(double));
    cs = Oss(sp, SiO2); d0 = Odiff_coeff(SiO2, sp, temp);
    for (i = 0; i < nn; i++) {
        int j = itf.n, is, mt = Si; double dln[2], l, ks, ci, v; extern int Orr_poly;
        if (nd[i]->mater != SiO2) continue;
        if ((is = node_mat(i, Si)) < 0) { is = node_mat(i, Poly); mt = Poly; }
        if (is < 0) continue;
        (void)dlocal_normal(i, mt, dln);
        l = hypot(dln[0], dln[1]); if (l <= 0) continue;
        itf.ox[j] = i; itf.si[j] = is; itf.pt[j] = pt_nd(i); itf.mt[j] = mt;
        itf.x[j] = xcord(pt_nd(i)); itf.y[j] = ycord(pt_nd(i));
        itf.nx[j] = dln[0] / l; itf.ny[j] = dln[1] / l;
        itf.gas[j] = itf.ng ? set_dist(itf.ng, itf.sg, itf.x[j], itf.y[j]) : 1e30;
        /* SUPREM's rate with orientation, Fermi level and thin dry oxide, as one surface rate: v N1 = ks C */
        {
            double noni_ = exp(nd[is]->sol[imptosol[Psi]] / kt);
            Orr_poly = mt == Poly;      /* rate of poly, as in the compress model */
            ks = Orr(temp, sp, dln, noni_);
            ci = cs / (1 + ks * itf.gas[j] / d0);
            v = Ovel(temp, sp, (float)ci, dln, noni_);
            Orr_poly = 0;
        }
        itf.vel[j] = v; itf.ks[j] = v * OX_N1(sp) / ci;
        itf.n++;
    }
}

/* sharp-interface oxide thickness after time t from thickness x (Deal and Grove, fastest orientation) */
static double grown(double x, double t)
{
    double aa = A_DealGrove, bb = B_DealGrove, g;
    g = sqrt(0.25*aa*aa + bb*t + x*x + aa*x) - 0.5*aa;
    if (gas_type == GAS_DRYO2) g += 1e-6;
    return g;
}

/* ---- mesh: SUPREM's triangles, bisected where the layer will pass ----------------------------------------------- */

struct etab { int n, cap, *head, *next, (*v)[2], *cnt, *mark; };
static int edge_id(struct etab *h, int a1, int b1, int add)
{
    int lo = a1 < b1 ? a1 : b1, hi = a1 < b1 ? b1 : a1, k = (int)(((unsigned)lo * 73856093u ^ (unsigned)hi * 19349663u) % (unsigned)h->cap), i;
    for (i = h->head[k]; i >= 0; i = h->next[i]) if (h->v[i][0] == lo && h->v[i][1] == hi) return i;
    if (!add) return -1;
    i = h->n++; h->v[i][0] = lo; h->v[i][1] = hi; h->cnt[i] = 0; h->mark[i] = -1; h->next[i] = h->head[k]; h->head[k] = i;
    return i;
}
static void etab_make(struct etab *h, const int *t, int nel)
{
    int i, k;
    h->n = 0; h->cap = 3*nel + 7;
    h->head = grab(h->cap, sizeof(int)); h->next = grab(3*nel, sizeof(int)); h->v = grab(3*nel, sizeof *h->v);
    h->cnt = grab(3*nel, sizeof(int)); h->mark = grab(3*nel, sizeof(int));
    for (i = 0; i < h->cap; i++) h->head[i] = -1;
    for (i = 0; i < nel; i++) for (k = 0; k < 3; k++) h->cnt[edge_id(h, t[3*i+(k+1)%3], t[3*i+(k+2)%3], 1)]++;
}
static void etab_free(struct etab *h) { free(h->head); free(h->next); free(h->v); free(h->cnt); free(h->mark); }

static double local_reach(double x, double y, double t_left, double *dist)
{
    int i, b = -1; double d = 1e30;
    for (i = 0; i < itf.n; i++) { double q = hypot(itf.x[i] - x, itf.y[i] - y); if (q < d) { d = q; b = i; } }
    *dist = itf.ns ? set_dist(itf.ns, itf.seg, x, y) : d;
    if (b < 0) return 0;
    return fmin(1.25 * (grown(itf.gas[b], t_left) - itf.gas[b]) / lam, 10 * eta_width) + 5 * eta_width;    /* worn() asks for the next piece */
}

static void build(float temp, double t_left, const struct emesh *from)
{
    struct emesh m; int *map, i, k, e, pass, nmax, emax; double h0 = eta_hw * eta_width, reach_max = 0, keep;
    double *bseg; int *btyp, nb = 0;    /* boundary edges of SUPREM's mesh: conditions of ours */
    double xlo = 1e30, xhi = -1e30, *dist, *reach;

    memset(&m, 0, sizeof m);
    for (i = 0; i < itf.n; i++) { double d; reach_max = fmax(reach_max, local_reach(itf.x[i], itf.y[i], t_left, &d)); }
    keep = reach_max + 1.5e-5;          /* silicon below this distance is rigid */
    map = grab(np, sizeof(int)); for (i = 0; i < np; i++) map[i] = -1;
    nmax = 4*np + 1000; emax = 4*ne + 1000;
    m.t = grab(3*emax, sizeof(int)); m.mat = grab(emax, sizeof(int)); m.x = grab(nmax, sizeof(double)); m.y = grab(nmax, sizeof(double));
    bseg = grab(12*ne, sizeof(double)); btyp = grab(3*ne, sizeof(int));
    {   /* choose the triangles */
        char *in = grab(ne, 1); double *pd = grab(np, sizeof(double));
        for (i = 0; i < np; i++) pd[i] = -1;
        for (e = 0; e < ne; e++) {
            int mt; if (dead_tri(e)) continue;
            mt = mat_reg(reg_tri(e));
            if (mt != Si) { in[e] = 1; continue; }
            for (k = 0; k < 3; k++) {
                int q = pt_nd(vert_tri(e, k));
                if (pd[q] < 0) pd[q] = itf.ns ? set_dist(itf.ns, itf.seg, xcord(q), ycord(q)) : 1e30;
                if (pd[q] < keep) in[e] = 1;
            }
        }
        for (e = 0; e < ne; e++) if (in[e]) {
            int s;
            for (k = 0; k < 3; k++) {
                int q = pt_nd(vert_tri(e, k));
                if (map[q] < 0) { map[q] = m.n; m.x[m.n] = xcord(q); m.y[m.n] = ycord(q); xlo = fmin(xlo, m.x[m.n]); xhi = fmax(xhi, m.x[m.n]); m.n++; }
                m.t[3*m.ne+k] = map[q];
            }
            m.mat[m.ne] = mat_reg(reg_tri(e));
            for (s = 0; s < 3; s++) {
                int q = tri[e]->nb[s], ty; double *g = bseg + 4*nb;
                if (q >= 0 && in[q]) continue;
                for (k = 0; k < 2; k++) { int pp = pt_nd(vert_tri(e, (s+1+k)%3)); g[2*k] = xcord(pp); g[2*k+1] = ycord(pp); }
                if (q >= 0 || q == BACKEDG) ty = FIXX | FIXY;           /* cut through the silicon, or the backside */
                else if (q == EXPOSED) ty = m.mat[m.ne] == SiO2 ? GASC : 0;
                else ty = fabs(g[3]-g[1]) >= fabs(g[2]-g[0]) ? FIXX : FIXY;     /* reflecting */
                btyp[nb++] = ty;
            }
            m.ne++;
        }
        free(in); free(pd);
    }
    free(map);

    /* longest-edge bisection until every element is as fine as its distance from the interface asks */
    for (pass = 0; pass < 60; pass++) {
        struct etab h; int *lon, any = 0, change, ne0 = m.ne;
        etab_make(&h, m.t, m.ne);
        lon = grab(m.ne, sizeof(int));
        dist = grab(m.n, sizeof(double)); reach = grab(m.n, sizeof(double));
        for (i = 0; i < m.n; i++) reach[i] = local_reach(m.x[i], m.y[i], t_left, &dist[i]);
        for (e = 0; e < m.ne; e++) {
            double best = -1, dm = 1e30, want; int be = -1, *t = m.t + 3*e;
            for (k = 0; k < 3; k++) {
                int a1 = t[(k+1)%3], b1 = t[(k+2)%3], id = edge_id(&h, a1, b1, 0); double l = hypot(m.x[a1]-m.x[b1], m.y[a1]-m.y[b1]);
                if (l > best*(1+1e-9) || (l > best*(1-1e-9) && id > be)) { best = l; be = id; }
            }
            lon[e] = be;
            for (k = 0; k < 3; k++) {
                double d = dist[t[k]] - (semi(m.mat[e]) ? reach[t[k]] : m.mat[e] == SiO2 ? 3*eta_width : 0);
                if (!reacts(m.mat[e])) d = dist[t[k]];
                if (d < dm) dm = d;
            }
            /* an element that straddles the zone counts from its closest corner */
            want = h0 + 0.3 * (dm > 0 ? dm : 0);
            if (best > 1.45 * want && m.ne < 120000) { h.mark[be] = -2; any = 1; }
        }
        free(dist); free(reach);
        if (!any) { free(lon); etab_free(&h); break; }
        do {
            change = 0;
            for (e = 0; e < ne0; e++) {
                int hit = 0; for (k = 0; k < 3; k++) if (h.mark[edge_id(&h, m.t[3*e+k], m.t[3*e+(k+1)%3], 0)] == -2) hit = 1;
                if (hit && h.mark[lon[e]] != -2) { h.mark[lon[e]] = -2; change = 1; }
            }
        } while (change);
        for (i = 0; i < h.n; i++) if (h.mark[i] == -2) {
            if (m.n >= nmax) { nmax *= 2; m.x = realloc(m.x, nmax*sizeof(double)); m.y = realloc(m.y, nmax*sizeof(double)); if (!m.x || !m.y) panic("eta oxidation: out of memory"); }
            m.x[m.n] = 0.5*(m.x[h.v[i][0]] + m.x[h.v[i][1]]); m.y[m.n] = 0.5*(m.y[h.v[i][0]] + m.y[h.v[i][1]]);
            h.mark[i] = m.n++;
        }
        if (m.ne + 3*ne0 >= emax) {
            emax = 2*(m.ne + 3*ne0); m.t = realloc(m.t, 3*emax*sizeof(int)); m.mat = realloc(m.mat, emax*sizeof(int));
            if (!m.t || !m.mat) panic("eta oxidation: out of memory");
        }
        for (e = 0; e < ne0; e++) {
            int *t = m.t + 3*e, r, a1, b1, c1, mid1, l1, l2;
            if (h.mark[lon[e]] < 0) continue;
            for (r = 0; r < 3; r++) if (edge_id(&h, t[(r+1)%3], t[(r+2)%3], 0) == lon[e]) break;
            a1 = t[r]; b1 = t[(r+1)%3]; c1 = t[(r+2)%3]; mid1 = h.mark[lon[e]];
            l1 = h.mark[edge_id(&h, a1, b1, 0)]; l2 = h.mark[edge_id(&h, c1, a1, 0)];
#define PUT(E_, A_, B__, C__) (m.t[3*(E_)] = (A_), m.t[3*(E_)+1] = (B__), m.t[3*(E_)+2] = (C__), m.mat[E_] = m.mat[e])
            if (l1 >= 0) { PUT(m.ne, a1, l1, mid1); m.ne++; PUT(m.ne, l1, b1, mid1); m.ne++; }
            else { PUT(m.ne, a1, b1, mid1); m.ne++; }
            if (l2 >= 0) { PUT(m.ne, l2, mid1, c1); m.ne++; PUT(e, a1, mid1, l2); }
            else PUT(e, a1, mid1, c1);
#undef PUT
        }
        free(lon); etab_free(&h);
    }

    m.eta = grab(m.n, sizeof(double)); m.c = grab(m.n, sizeof(double)); m.bc = grab(m.n, 1);
    m.ref = grab(m.ne, sizeof(double)); m.p = grab(m.ne, sizeof(double)); m.dx = grab(m.ne, sizeof(double)); m.dy = grab(m.ne, sizeof(double)); m.dxy = grab(m.ne, sizeof(double)); m.soft = grab(m.ne, sizeof(double));
    for (e = 0; e < m.ne; e++) m.soft[e] = 1;
    {   /* boundary conditions, from SUPREM's boundary edges */
        struct etab h; etab_make(&h, m.t, m.ne);
        for (i = 0; i < h.n; i++) if (h.cnt[i] == 1) {
            int a1 = h.v[i][0], b1 = h.v[i][1], b = -1; double d = 1e30, xm = 0.5*(m.x[a1]+m.x[b1]), ym = 0.5*(m.y[a1]+m.y[b1]);
            for (k = 0; k < nb; k++) { double q = seg_dist(bseg + 4*k, xm, ym); if (q < d) { d = q; b = k; } }
            if (b >= 0) { m.bc[a1] |= btyp[b]; m.bc[b1] |= btyp[b]; }
        }
        for (i = 0; i < m.n; i++) if (m.x[i] <= xlo + 1e-10 || m.x[i] >= xhi - 1e-10) m.bc[i] |= FIXX;
        etab_free(&h);
    }
    free(bseg); free(btyp);

    if (!from) {        /* layer around SUPREM's interface */
        int *side = grab(m.n, sizeof(int));
        for (e = 0; e < m.ne; e++) for (k = 0; k < 3; k++) side[m.t[3*e+k]] |= semi(m.mat[e]) ? 1 : 2;
        for (i = 0; i < m.n; i++) {
            double d = itf.ns ? set_dist(itf.ns, itf.seg, m.x[i], m.y[i]) : 1e30, z;
            if (side[i] == 2) d = -d; else if (side[i] == 3 && d < 1e-10) d = 0;
            z = d / (1.2 * eta_width);
            m.eta[i] = z > 40 ? 1 : z < -40 ? 0 : 1 / (1 + exp(-z));
        }
        free(side);
    } else {
        double w[3];
        for (i = 0; i < m.n; i++) {
            int q = locate(from, m.x[i], m.y[i], w); const int *t = from->t + 3*q;
            m.eta[i] = w[0]*from->eta[t[0]] + w[1]*from->eta[t[1]] + w[2]*from->eta[t[2]];
            m.c[i] = w[0]*from->c[t[0]] + w[1]*from->c[t[1]] + w[2]*from->c[t[2]];
        }
        for (e = 0; e < m.ne; e++) {
            const int *t = m.t + 3*e;
            int q = locate(from, (m.x[t[0]]+m.x[t[1]]+m.x[t[2]])/3, (m.y[t[0]]+m.y[t[1]]+m.y[t[2]])/3, w);
            m.p[e] = from->p[q]; m.dx[e] = from->dx[q]; m.dy[e] = from->dy[q]; m.dxy[e] = from->dxy[q]; m.soft[e] = from->soft[q];
        }
    }
    for (e = 0; e < m.ne; e++) m.ref[e] = 0.5 * fabs(area2(&m, e)) / (reacts(m.mat[e]) ? swell(eta_el(&m, e)) : 1);
    mesh_free(&cur); cur = m; n_built++;
    if (verbose >= V_CHAT || getenv("SUPREM4_ETA_DIAG"))
        fprintf(stderr, "[eta] mesh %d%s at time %g: %d nodes, %d elements, element %.3g nm, reach %.3g nm\n", n_built, from ? " (fields carried over)" : "",
                total, cur.n, cur.ne, 1e7*h0, 1e7*reach_max);
}

/* ---- sparse systems --------------------------------------------------------------------------------------------- */

struct sys { int n, *ap, *ai, *pos; double *ax; void *sym; };     /* pos: place of the 9 entries of each element */
static struct sys scal, vect; static int sys_built = -1;

static int icmp(const void *a1, const void *b1) { int x = *(const int *)a1, y = *(const int *)b1; return x < y ? -1 : x > y; }
static void sys_free(struct sys *s) { free(s->ap); free(s->ai); free(s->pos); free(s->ax); if (s->sym) umfpack_di_free_symbolic(&s->sym); memset(s, 0, sizeof *s); }

static void sys_make(const struct emesh *m)
{
    int i, j, k, e, nz = 0, *cnt, **row;
    if (sys_built == n_built) return;
    sys_free(&scal); sys_free(&vect); sys_built = n_built;
    cnt = grab(m->n + 1, sizeof(int)); row = grab(m->n, sizeof *row);
    for (e = 0; e < 3*m->ne; e++) cnt[m->t[e]] += 3;
    for (i = 0; i < m->n; i++) { row[i] = grab(cnt[i] + 1, sizeof(int)); cnt[i] = 0; row[i][cnt[i]++] = i; }
    for (e = 0; e < m->ne; e++) for (j = 0; j < 3; j++) for (k = 0; k < 3; k++) if (j != k) { int c1 = m->t[3*e+j]; row[c1][cnt[c1]++] = m->t[3*e+k]; }
    scal.n = m->n; scal.ap = grab(m->n + 1, sizeof(int));
    for (i = 0; i < m->n; i++) {
        int u = 0; qsort(row[i], cnt[i], sizeof(int), icmp);
        for (k = 0; k < cnt[i]; k++) if (!k || row[i][k] != row[i][k-1]) row[i][u++] = row[i][k];
        cnt[i] = u; nz += u; scal.ap[i+1] = nz;
    }
    scal.ai = grab(nz, sizeof(int)); scal.ax = grab(nz, sizeof(double)); scal.pos = grab(9*m->ne, sizeof(int));
    for (i = 0; i < m->n; i++) { memcpy(scal.ai + scal.ap[i], row[i], cnt[i]*sizeof(int)); free(row[i]); }
    free(row); free(cnt);
    for (e = 0; e < m->ne; e++) for (j = 0; j < 3; j++) for (k = 0; k < 3; k++) {     /* column j, row k */
        int c1 = m->t[3*e+j], r = m->t[3*e+k], *f = bsearch(&r, scal.ai + scal.ap[c1], scal.ap[c1+1] - scal.ap[c1], sizeof(int), icmp);
        scal.pos[9*e+3*j+k] = (int)(f - scal.ai);
    }
    /* two displacements per node: column 2j+b starts at 4 ap[j] + 2 b len */
    vect.n = 2*m->n; vect.ap = grab(2*m->n + 1, sizeof(int)); vect.ai = grab(4*nz, sizeof(int)); vect.ax = grab(4*nz, sizeof(double));
    for (i = 0; i < m->n; i++) {
        int len = scal.ap[i+1] - scal.ap[i], b;
        for (b = 0; b < 2; b++) {
            int st = 4*scal.ap[i] + 2*b*len; vect.ap[2*i+b] = st;
            for (k = 0; k < len; k++) { vect.ai[st+2*k] = 2*scal.ai[scal.ap[i]+k]; vect.ai[st+2*k+1] = 2*scal.ai[scal.ap[i]+k] + 1; }
        }
    }
    vect.ap[2*m->n] = 4*nz;
}

static void sys_check(int st) { if (st != UMFPACK_OK) { fprintf(stderr, "[eta] linear solver status %d\n", st); panic("eta oxidation: the linear system failed"); } }
static void *sys_factor(struct sys *s)
{
    double ctl[UMFPACK_CONTROL], info[UMFPACK_INFO]; void *num = NULL;
    umfpack_di_defaults(ctl);
    if (!s->sym) sys_check(umfpack_di_symbolic(s->n, s->n, s->ap, s->ai, s->ax, &s->sym, ctl, info));
    sys_check(umfpack_di_numeric(s->ap, s->ai, s->ax, s->sym, &num, ctl, info));
    return num;
}
static void sys_solve(struct sys *s, void *num, double *b, double *x)
{
    double ctl[UMFPACK_CONTROL], info[UMFPACK_INFO];
    umfpack_di_defaults(ctl);
    sys_check(umfpack_di_solve(UMFPACK_A, s->ap, s->ai, s->ax, x, b, num, ctl, info));
}

/* ---- one time step ---------------------------------------------------------------------------------------------- */

struct info { int steps, newton, mech; double pmax, area_err; };

/* gradients of the three shape functions; returns the area */
static double shape(const struct emesh *m, int e, double *b, double *g)
{
    const int *t = m->t + 3*e; double a2 = area2(m, e); int k;
    for (k = 0; k < 3; k++) { int u = t[(k+1)%3], w = t[(k+2)%3]; b[k] = (m->y[u] - m->y[w]) / a2; g[k] = (m->x[w] - m->x[u]) / a2; }
    return 0.5 * fabs(a2);
}

/* a / sinh a: Eyring viscosity over its low-stress value at the shear stress a = tau Vc / 2kT */
static double eyring(double a1) { return a1 < 1e-4 ? 1 : a1 > 600 ? a1 * 2 * exp(-600.) : a1 / sinh(a1); }

/* Viscosity factor at the end of a step x0 = h G / mu0 that starts at shear stress sold (three components) with
 * the strain increment de (deviatoric, tensor): the stress must fit the viscosity it is computed with */
static double softened(double x0, double g, const double *sold, const double *de, double sc)
{
    double lo = -60, hi = 0; int k;
    for (k = 0; k < 40; k++) {
        double f = 0.5 * (lo + hi), x = x0 * exp(-f), d = exp(-fmin(x, 700)), c = x < 1e-8 ? 1 : (1 - d) / x, a1, b1;
        a1 = d * 0.5 * (sold[0] - sold[1]) + 2*g*c * 0.5 * (de[0] - de[1]); b1 = d * sold[2] + 2*g*c * de[2];
        if (log(eyring(hypot(a1, b1) / sc)) < f) hi = f; else lo = f;
        if (hi - lo < 1e-3) break;
    }
    return exp(0.5 * (lo + hi));
}

/* stress increment law of element e: total strain (exx, eyy, exy tensor), stress-free strain z[4] = xx yy zz xy */
static void stress_of(double kbulk, double g, double f, const double *old, const double *eps, const double *z, double *out)
{
    double te = eps[0] + eps[1] - z[0] - z[1] - z[2];
    out[0] = old[0] - kbulk * te;                                      /* pressure */
    out[1] = f * old[1] + 2*g * (eps[0] - z[0] - te/3);
    out[2] = f * old[2] + 2*g * (eps[1] - z[1] - te/3);
    out[3] = f * old[3] + 2*g * (eps[2] - z[3]);
}

/* advance m by dt; 0 if an element would collapse */
static int advance(struct emesh *m, double dt, float temp, struct info *inf)
{
    int sp = gas_type, i, j, k, e, it, *near_ = grab(m->n, sizeof(int)), ok = 1; double done = 0, kt = kb * temp * ERG;
    double cs, d0, n1 = OX_N1(sp), vmax = 0;
    double *km = grab(m->n, sizeof(double)), *aa = grab(m->n, sizeof(double)), *vol = grab(m->n, sizeof(double)), *pn = grab(m->n, sizeof(double)), *wn = grab(m->n, sizeof(double));
    double *en = grab(m->n, sizeof(double)), *r = grab(2*m->n, sizeof(double)), *u = grab(2*m->n, sizeof(double)), *mn = grab(5*m->n, sizeof(double)), *me = grab(4*m->ne, sizeof(double)), *rb = grab(2*m->n, sizeof(double));
    double *gr = grab(m->ne, sizeof(double)), *z0 = grab(4*m->ne, sizeof(double)), *rk = grab(itf.n, sizeof(double)), *ra = grab(itf.n, sizeof(double));
    float Oss(); double Odiff_coeff();

    cs = Oss(sp, SiO2); d0 = Odiff_coeff(SiO2, sp, temp);
    sys_make(m);
    for (i = 0; i < itf.n; i++) { vmax = fmax(vmax, itf.vel[i]); layer_rates(itf.ks[i], d0, &rk[i], &ra[i]); }
    if (getenv("SUPREM4_ETA_DIAG") && itf.n) fprintf(stderr, "[eta] rates: ks %.6g cm/s D0 %.6g cm2/s C* %.6g N1 %.6g -> kmax %.6g 1/s a %.6g cm2/s; gas %.4g nm, v %.4g nm/s\n", itf.ks[0], d0, cs, n1, rk[0], ra[0], 1e7*itf.gas[0], 1e7*itf.vel[0]);
    for (i = 0; i < m->n; i++) {
        double d = 1e30; int b = 0;
        for (j = 0; j < itf.n; j++) { double q = (itf.x[j]-m->x[i])*(itf.x[j]-m->x[i]) + (itf.y[j]-m->y[i])*(itf.y[j]-m->y[i]); if (q < d) { d = q; b = j; } }
        near_[i] = b;
    }
    for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) for (k = 0; k < 3; k++) vol[m->t[3*e+k]] += m->ref[e] / 3;

    while (done < dt * (1 - 1e-12) && ok) {
        double h = dt - done, lim = 0.25 * eta_width * lam / (vmax > 0 ? vmax : 1e-30), cmax = 0;
        if (h > lim) h = h > 2*lim ? lim : 0.5*h;
        /* pressure at the nodes, for the rates */
        for (i = 0; i < m->n; i++) pn[i] = wn[i] = 0;
        if (stress_dep) for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) for (k = 0; k < 3; k++) { pn[m->t[3*e+k]] += m->ref[e] * m->p[e]; wn[m->t[3*e+k]] += m->ref[e]; }
        for (i = 0; i < m->n; i++) {
            double fk; pn[i] = wn[i] > 0 && pn[i] > 0 ? pn[i] / wn[i] : 0;
            fk = itf.n ? exp(-pn[i] * Vr / kt) : 0;
            km[i] = itf.n ? rk[near_[i]] * fk : 0; aa[i] = itf.n ? ra[near_[i]] * fk : d0;
        }
        /* oxidant: div(D grad C) = kmax eta_new C with eta_new = eta / (1 + kmax h C / (lam N1)), Newton.  The diffusivity
         * and the stretch of the elements also belong to the end of the step (taken from the previous iterate): with
         * eta of its beginning the layer always lags and growth is several percent slow */
        for (i = 0; i < m->n; i++) if (m->bc[i] & GASC) m->c[i] = cs;
        for (it = 0; it < 40; it++) {
            double big = 0, fac = it < 12 ? 1 : 0.5; void *num;
            for (k = 0; k < scal.ap[scal.n]; k++) scal.ax[k] = 0;
            for (i = 0; i < m->n; i++) { r[i] = 0; en[i] = m->eta[i] / (1 + km[i] * h * m->c[i] / (lam * n1)); }
            for (e = 0; e < m->ne; e++) {
                double b[3], g[3], ar, dd, et, pe, r0, ra3, sw, fx = 0, fy = 0, dde; const int *t = m->t + 3*e;
                if (!reacts(m->mat[e])) continue;
                ar = shape(m, e, b, g);
                et = (en[t[0]] + en[t[1]] + en[t[2]]) / 3; pe = (pn[t[0]] + pn[t[1]] + pn[t[2]]) / 3;
                r0 = exp(pe * Vd / kt) / d0; ra3 = 3 / (aa[t[0]] + aa[t[1]] + aa[t[2]] + 1e-300); sw = swell(et);
                dd = swell(eta_el(m, e)) / sw / (r0 + et * ra3);
                dde = dd * ((lam - 1) / sw - ra3 / (r0 + et * ra3)) / 3;        /* per nodal eta */
                for (j = 0; j < 3; j++) { fx += b[j] * m->c[t[j]]; fy += g[j] * m->c[t[j]]; }
                for (k = 0; k < 3; k++) {
                    double w1 = ar * (b[k]*fx + g[k]*fy);
                    r[t[k]] -= dd * w1;
                    if (!(m->bc[t[k]] & GASC)) for (j = 0; j < 3; j++) if (!(m->bc[t[j]] & GASC)) {
                        double q = km[t[j]] * h / (lam * n1), s1 = 1 + q * m->c[t[j]];
                        scal.ax[scal.pos[9*e+3*j+k]] += ar * dd * (b[j]*b[k] + g[j]*g[k]) - w1 * dde * m->eta[t[j]] * q / (s1*s1);
                    }
                }
            }
            for (i = 0; i < m->n; i++) {
                double q = km[i] * h / (lam * n1), s = 1 + q * m->c[i]; int dg;
                for (dg = scal.ap[i]; scal.ai[dg] != i; dg++);
                if ((m->bc[i] & GASC) || vol[i] <= 0) { scal.ax[dg] = 1; r[i] = 0; continue; }
                r[i] -= vol[i] * km[i] * m->eta[i] * m->c[i] / s;
                scal.ax[dg] += vol[i] * km[i] * m->eta[i] / (s*s) + 1e-30;
            }
            num = sys_factor(&scal); sys_solve(&scal, num, r, u); umfpack_di_free_numeric(&num);
            for (i = 0; i < m->n; i++) {      /* obtuse elements can ask for a slightly negative C: the change counts after the cut at zero */
                double c0 = m->c[i];
                m->c[i] = fmax(c0 + fac * u[i], 0); big = fmax(big, fabs(m->c[i] - c0) / fac);
            }
            inf->newton++;
            if (big < 1e-7 * cs) break;
        }
        if (it == 40) panic("eta oxidation: the oxidant equation did not converge");
        for (i = 0; i < m->n; i++) en[i] = vol[i] > 0 ? m->eta[i] / (1 + km[i] * h * m->c[i] / (lam * n1)) : m->eta[i];
        for (i = 0; i < m->n; i++) cmax = fmax(cmax, m->c[i]);

        /* displacements */
        for (e = 0; e < m->ne; e++) {
            const int *t = m->t + 3*e;
            gr[e] = reacts(m->mat[e]) ? swell((en[t[0]]+en[t[1]]+en[t[2]])/3) / swell(eta_el(m, e)) - 1 : 0;
            z0[4*e] = z0[4*e+1] = z0[4*e+2] = gr[e] / 3; z0[4*e+3] = 0;
        }
        {
            int solve; void *mech; int pass, more; double sc = stress_dep && Vc > 0 ? 2 * kt / Vc : 0, *kb_ = grab(m->ne, sizeof(double)), *gg = grab(m->ne, sizeof(double)), *xx0 = grab(m->ne, sizeof(double)), *g_ = grab(m->ne, sizeof(double)), *f_ = grab(m->ne, sizeof(double));
            for (e = 0; e < m->ne; e++) {
                int mt = m->mat[e]; double et = eta_el(m, e), g0, tau, mu;
                double eo = E[SiO2], po = pr[SiO2], muo = mu0[sp == H2O ? MAXMAT : SiO2] * exp(mue[sp == H2O ? MAXMAT : SiO2] / (kb * temp));
                if (reacts(mt)) {       /* mixture: moduli by volume, flow of the oxide part */
                    int sm = mt == Poly ? Poly : Si; double go = eo / (2*(1+po)), gs = E[sm] / (2*(1+pr[sm])), ko = eo / (3*(1-2*po)), ks = E[sm] / (3*(1-2*pr[sm]));
                    g0 = et*gs + (1-et)*go; kb_[e] = et*ks + (1-et)*ko; tau = muo / go / fmax(1-et, 1e-12);
                } else {
                    mu = mu0[mt] * exp(mue[mt] / (kb * temp)); g0 = E[mt] / (2*(1+pr[mt])); kb_[e] = E[mt] / (3*(1-2*pr[mt])); tau = mu / g0;
                }
                gg[e] = g0; xx0[e] = h / tau;
            }
            for (pass = 0, more = 1; more; pass++) {
            for (e = 0; e < m->ne; e++) {
                double x_ = xx0[e] / (sc > 0 && reacts(m->mat[e]) ? m->soft[e] : 1);
                f_[e] = exp(-fmin(x_, 700));
                g_[e] = x_ < 1e-8 ? gg[e] : gg[e] * (1 - f_[e]) / x_;   /* (3.34) */
                if (g_[e] < 1e-4 * kb_[e]) g_[e] = 1e-4 * kb_[e];       /* keeps linear triangles from locking */
            }
            /* one matrix; right-hand sides: stress carried over (rb) and the new volume */
            for (k = 0; k < vect.ap[vect.n]; k++) vect.ax[k] = 0;
            memset(rb, 0, 2*m->n*sizeof(double));
            for (e = 0; e < m->ne; e++) {
                double b[3], g[3], ar = shape(m, e, b, g), l1 = kb_[e] + 4*g_[e]/3, l2 = kb_[e] - 2*g_[e]/3; const int *t = m->t + 3*e;
                for (k = 0; k < 3; k++) {
                    rb[2*t[k]]   -= ar * (b[k] * (f_[e]*m->dx[e] - m->p[e]) + g[k] * f_[e]*m->dxy[e]);
                    rb[2*t[k]+1] -= ar * (g[k] * (f_[e]*m->dy[e] - m->p[e]) + b[k] * f_[e]*m->dxy[e]);
                }
                for (j = 0; j < 3; j++) {
                    int c1 = t[j], len = scal.ap[c1+1] - scal.ap[c1];
                    for (k = 0; k < 3; k++) {
                        int off = scal.pos[9*e+3*j+k] - scal.ap[c1], st = 4*scal.ap[c1] + 2*off;
                        vect.ax[st]           += ar * (l1*b[k]*b[j] + g_[e]*g[k]*g[j]);
                        vect.ax[st+1]         += ar * (l2*g[k]*b[j] + g_[e]*b[k]*g[j]);
                        vect.ax[st+2*len]     += ar * (l2*b[k]*g[j] + g_[e]*g[k]*b[j]);
                        vect.ax[st+2*len+1]   += ar * (l1*g[k]*g[j] + g_[e]*b[k]*b[j]);
                    }
                }
            }
            for (j = 0; j < vect.n; j++) {      /* fixed displacements */
                int fj = m->bc[j/2] & (j%2 ? FIXY : FIXX);
                for (k = vect.ap[j]; k < vect.ap[j+1]; k++) {
                    i = vect.ai[k];
                    if (fj || (m->bc[i/2] & (i%2 ? FIXY : FIXX))) vect.ax[k] = i == j ? 1e12 : 0;
                }
            }
            mech = sys_factor(&vect);
            for (solve = 0; solve < (eta_iso ? 1 : 2); solve++) {
                int last = eta_iso || solve;
                for (i = 0; i < 2*m->n; i++) r[i] = last ? rb[i] : 0;
                for (e = 0; e < m->ne; e++) if (gr[e] != 0) {
                    double b[3], g[3], ar = shape(m, e, b, g), old[4] = {0,0,0,0}, zero[3] = {0,0,0}, s0[4]; const int *t = m->t + 3*e;
                    stress_of(kb_[e], g_[e], f_[e], old, zero, z0 + 4*e, s0);
                    for (k = 0; k < 3; k++) {
                        r[2*t[k]]   -= ar * (b[k] * (s0[1] - s0[0]) + g[k] * s0[3]);
                        r[2*t[k]+1] -= ar * (g[k] * (s0[2] - s0[0]) + b[k] * s0[3]);
                    }
                }
                for (j = 0; j < vect.n; j++) if (m->bc[j/2] & (j%2 ? FIXY : FIXX)) r[j] = 0;
                sys_solve(&vect, mech, r, u);
                /* (7.16): direct the new volume along the strain it causes itself.  The thesis takes the total strain; far from
                 * a mask edge the elastic strain spreading from the edge then steers the expansion sideways wherever little
                 * grows per step, and the open field locks in compression.  Principal axes, extension only. */
                if (!last) {        /* that strain, averaged over about the width of the layer: single elements scatter, and scatter only ever adds sideways expansion */
                    int np_ = (int)(2.5 / (eta_hw*eta_hw) + 0.5), ps; if (np_ < 2) np_ = 2; if (np_ > 40) np_ = 40;
                    for (e = 0; e < m->ne; e++) {
                        double b[3], g[3], *q = me + 4*e; const int *t = m->t + 3*e;
                        q[0] = q[1] = q[2] = q[3] = 0; if (!reacts(m->mat[e])) continue;
                        shape(m, e, b, g);
                        for (k = 0; k < 3; k++) { q[0] += b[k]*u[2*t[k]]; q[1] += g[k]*u[2*t[k]+1]; q[3] += 0.5*(g[k]*u[2*t[k]] + b[k]*u[2*t[k]+1]); }
                    }
                    for (ps = 0; ps < np_; ps++) {
                        memset(mn, 0, 5*m->n*sizeof(double));
                        for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) for (k = 0; k < 3; k++) {
                            double *w1 = mn + 5*m->t[3*e+k], ar = m->ref[e];
                            w1[0] += ar*me[4*e]; w1[1] += ar*me[4*e+1]; w1[3] += ar*me[4*e+3]; w1[4] += ar;
                        }
                        for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) for (j = 0; j < 4; j++) {
                            me[4*e+j] = 0; for (k = 0; k < 3; k++) me[4*e+j] += mn[5*m->t[3*e+k]+j] / mn[5*m->t[3*e+k]+4] / 3;
                        }
                    }
                }
                if (!last) for (e = 0; e < m->ne; e++) if (gr[e] != 0) {
                    double ex = me[4*e], ey = me[4*e+1], exy = me[4*e+3], md, rd, p1, p2, cx, cy, f1;
                    md = 0.5*(ex + ey); rd = hypot(0.5*(ex - ey), exy); p1 = fmax(md + rd, 0); p2 = fmax(md - rd, 0);
                    f1 = p1 + p2 > 0 ? p1 / (p1 + p2) : 0.5;
                    if (rd > 0) { cx = 0.5*(ex - ey)/rd; cy = exy/rd; } else cx = cy = 0;       /* cos, sin of twice the angle */
                    z0[4*e] = gr[e] * (0.5 + (f1 - 0.5)*cx); z0[4*e+1] = gr[e] * (0.5 - (f1 - 0.5)*cx);
                    z0[4*e+2] = 0; z0[4*e+3] = gr[e] * (f1 - 0.5)*cy;
                }
            }
            umfpack_di_free_numeric(&mech); inf->mech++;
            /* Neighbouring linear triangles see different mean eta, so their expansions do not fit together although the
             * exact ones do.  The strain left after the expansion is therefore averaged over the elements around each
             * node, in the increment only: the stored stress is not smoothed again and again. */
            memset(me, 0, 4*m->ne*sizeof(double)); memset(mn, 0, 5*m->n*sizeof(double));
            for (e = 0; e < m->ne; e++) {
                double b[3], g[3], ar = shape(m, e, b, g), *q = me + 4*e; const int *t = m->t + 3*e;
                for (k = 0; k < 3; k++) { q[0] += b[k]*u[2*t[k]]; q[1] += g[k]*u[2*t[k]+1]; q[3] += 0.5*(g[k]*u[2*t[k]] + b[k]*u[2*t[k]+1]); }
                for (j = 0; j < 4; j++) q[j] -= z0[4*e+j];
                if (reacts(m->mat[e])) for (k = 0; k < 3; k++) { for (j = 0; j < 4; j++) mn[5*t[k]+j] += ar*q[j]; mn[5*t[k]+4] += ar; }
            }
            for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) for (j = 0; j < 4; j++) {
                const int *t = m->t + 3*e; me[4*e+j] = 0;
                for (k = 0; k < 3; k++) me[4*e+j] += mn[5*t[k]+j] / mn[5*t[k]+4] / 3;
            }
            /* stress-dependent viscosity (Vc, as in the viscous model): repeat until stress and viscosity agree */
            more = 0;
            if (sc > 0) for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) {
                double so[3], de[3], q; so[0] = m->dx[e]; so[1] = m->dy[e]; so[2] = m->dxy[e]; de[0] = me[4*e]; de[1] = me[4*e+1]; de[2] = me[4*e+3];
                q = softened(xx0[e], gg[e], so, de, sc);
                if (fabs(log(q / m->soft[e])) > 0.2 && xx0[e] / q > 0.05 && pass < 5) more = 1;
                m->soft[e] = pass < 2 ? q : sqrt(q * m->soft[e]);
            }
            }
            for (e = 0; e < m->ne; e++) {
                double ep[3], zz[4] = {0,0,0,0}, old[4], s1[4];
                ep[0] = me[4*e]; ep[1] = me[4*e+1]; ep[2] = me[4*e+3]; zz[2] = -me[4*e+2];
                old[0] = m->p[e]; old[1] = m->dx[e]; old[2] = m->dy[e]; old[3] = m->dxy[e];
                stress_of(kb_[e], g_[e], f_[e], old, ep, zz, s1);
                m->p[e] = s1[0]; m->dx[e] = s1[1]; m->dy[e] = s1[2]; m->dxy[e] = s1[3];
            }
            free(kb_); free(g_); free(f_); free(gg); free(xx0);
        }
        for (e = 0; e < m->ne; e++) gr[e] = area2(m, e);
        for (i = 0; i < m->n; i++) { m->x[i] += u[2*i]; m->y[i] += u[2*i+1]; m->eta[i] = en[i]; }
        for (e = 0; e < m->ne; e++) if (area2(m, e) * gr[e] <= 0 || fabs(area2(m, e)) < 0.2 * fabs(gr[e])) ok = 0;
        done += h; inf->steps++;
    }
    inf->pmax = 0;
    for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) inf->pmax = fmax(inf->pmax, m->p[e]);
    {
        double sa = 0, sr = 0;
        for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) { double q = m->ref[e] * swell(eta_el(m, e)); sa += 0.5*fabs(area2(m, e)) - q; sr += q; }
        inf->area_err = sr > 0 ? sa / sr : 0;
    }
    free(near_); free(km); free(aa); free(vol); free(pn); free(wn); free(en); free(r); free(u); free(mn); free(me); free(rb); free(gr); free(z0); free(rk); free(ra);
    return ok;
}

/* ---- the line eta = 0.5 ----------------------------------------------------------------------------------------- */

static double logit(double q) { if (q < 1e-15) q = 1e-15; if (q > 1 - 1e-15) q = 1 - 1e-15; return log(q / (1 - q)); }
static int iso_line(const struct emesh *m, double **out)
{
    int e, k, n = 0; double *s = grab(4*m->ne, sizeof(double));
    for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) {
        const int *t = m->t + 3*e; int c = 0;
        for (k = 0; k < 3 && c < 2; k++) {
            int a1 = t[k], b1 = t[(k+1)%3]; double p1 = m->eta[a1] - 0.5, q1 = m->eta[b1] - 0.5, f;
            if ((p1 >= 0) == (q1 >= 0)) continue;
            f = logit(m->eta[a1]) / (logit(m->eta[a1]) - logit(m->eta[b1]));    /* the layer is close to a logistic curve */
            s[4*n+2*c] = m->x[a1] + f*(m->x[b1]-m->x[a1]); s[4*n+2*c+1] = m->y[a1] + f*(m->y[b1]-m->y[a1]); c++;
        }
        if (c == 2) n++;
    }
    *out = s;
    return n;
}
/* signed distance along the normal from interface point i to the line; 1e30: not found within lim */
static double hit(int n, const double *s, int i, double nx, double ny, double lim)
{
    double b = 1e30; int k;
    for (k = 0; k < n; k++) {
        const double *q = s + 4*k; double vx = q[2]-q[0], vy = q[3]-q[1], det = nx*(-vy) + ny*vx, rx = q[0]-itf.x[i], ry = q[1]-itf.y[i], l, u;
        if (fabs(det) < 1e-30) continue;
        l = (rx*(-vy) + ry*vx) / det; u = (nx*ry - ny*rx) / det;
        if (u < -1e-6 || u > 1 + 1e-6 || fabs(l) > lim) continue;
        if (fabs(l) < fabs(b)) b = l;
    }
    return b;
}

/* ---- a gate that moves -------------------------------------------------------------------------------------------- */

/* Poly rides on the oxide in this model.  What oxidation consumes is then its velocity against the oxide, not its velocity:
 * vs of the poly node, vo of the oxide node at the same point -> *cx, *cy.  0: another model or material, use vs as before */
int eta_consumed(int mater, double vsx, double vsy, double vox, double voy, double *cx, double *cy)
{
    if (oxide_model != O_ETA || mater != Poly) return 0;
    *cx = (vsx - vox) / alpha[SiO2][Si]; *cy = (vsy - voy) / alpha[SiO2][Si];
    return 1;
}

/* ---- called by oxide_vel ---------------------------------------------------------------------------------------- */

void eta_card(double end) { card_end = end; }
void eta_reset(void) { have = 0; t_cur = 0; dt_trial = 0; }

/* the layer must stay on fine elements of sound shape */
static int worn(const struct emesh *m)
{
    int e, k;
    for (e = 0; e < m->ne; e++) if (reacts(m->mat[e])) {
        const int *t = m->t + 3*e; double q = eta_el(m, e), l = 0, a1 = 0.5*fabs(area2(m, e));
        for (k = 0; k < 3; k++) l = fmax(l, hypot(m->x[t[k]]-m->x[t[(k+1)%3]], m->y[t[k]]-m->y[t[(k+1)%3]]));
        if (a1 < 0.02*l*l) return 2;
        if (q > 0.02 && q < 0.98 && sqrt(m->ref[e]) > 1.5*eta_hw*eta_width) return 1;
    }
    return 0;
}

int eta_growth(float temp, double dt)
{
    int i, xs = imptosol[XVEL], ys = imptosol[YVEL], ns0, ns1, k, fresh = 0; double *s0, *s1, xlo = 1e30, xhi = -1e30, off = 0; int noff = 0;
    struct info inf = {0, 0, 0, 0, 0}; char *isif; double *vb;
    static int said = 0;

    lam = alpha[SiO2][Si]; wave_table();
    if (!said++) fprintf(stderr, "[eta] diffuse-interface oxidation (experimental): layer width %.3g nm, %s expansion strain\n", 1e7*eta_width, eta_iso ? "isotropic" : "two-step");

    /* bring the accepted state to SUPREM's time, with the rates of the step SUPREM took */
    if (have && total > t_cur * (1 + 1e-12)) {
        double d = total - t_cur;
        if (tri_al.n && fabs(d - dt_trial) <= 1e-9 * dt_trial) { struct emesh q = cur; cur = tri_al; tri_al = q; }
        else if (itf.n && !advance(&cur, d, temp, &inf)) have = 0;
        t_cur = total;
    } else if (have && total < t_cur) have = 0;                        /* a new diffuse card */

    read_interface(temp);
    if (!itf.n) { WipeVel(); return 0; }
    for (i = 0; i < np; i++) { if (dead_pt(i)) continue; xlo = fmin(xlo, xcord(i)); xhi = fmax(xhi, xcord(i)); }

    if (have) {         /* does the line still lie on SUPREM's interface?  no: the structure was changed */
        ns0 = iso_line(&cur, &s0);
        for (i = 0; i < itf.n; i++) { double q = hit(ns0, s0, i, itf.nx[i], itf.ny[i], 20*eta_width); if (q < 1e29) { off += q*q; noff++; } }
        free(s0);
        off = noff ? sqrt(off/noff) : 1e30;
        if (noff < 0.7*itf.n || off > fmax(eta_width, 2e-7)) {
            fprintf(stderr, "[eta] time %g: layer %.3g nm from the interface (%d of %d points found), started again\n", total, 1e7*off, noff, itf.n);
            have = 0;
        }
    }
    if (!have) {        /* two reaction layers in one thin film? */
        static int warned = 0; double gap = 1e30; int j;
        for (i = 0; i < itf.n; i++) if (itf.mt[i] == Poly) for (j = 0; j < itf.n; j++) if (itf.mt[j] == Si) gap = fmin(gap, hypot(itf.x[i]-itf.x[j], itf.y[i]-itf.y[j]));
        if (gap < 4*eta_width && !warned++) fprintf(stderr, "[eta] warning: %.3g nm of oxide between poly and silicon, reaction layer %.3g nm: use method layer.width=%.2g for growth under the poly\n", 1e7*gap, 1e7*eta_width, 1e4*gap/4);
    }
    if (!have) { build(temp, fmax(card_end - total, dt), NULL); have = 1; t_cur = total; fresh = 1; }
    else if ((k = worn(&cur))) { struct emesh old; memset(&old, 0, sizeof old); mesh_copy(&old, &cur); build(temp, fmax(card_end - total, dt), &old); mesh_free(&old); }

    memset(&inf, 0, sizeof inf);
    mesh_copy(&tri_al, &cur);
    if (!advance(&tri_al, dt, temp, &inf)) {    /* a collapsing element: new mesh, once more */
        struct emesh old; memset(&old, 0, sizeof old); mesh_copy(&old, &cur);
        build(temp, fmax(card_end - total, dt), &old); mesh_free(&old);
        mesh_copy(&tri_al, &cur); memset(&inf, 0, sizeof inf);
        if (!advance(&tri_al, dt, temp, &inf)) fprintf(stderr, "[eta] time %g: an element collapses within the step\n", total);
    }
    dt_trial = dt;

    WipeVel();
    isif = grab(np, 1);
    ns0 = iso_line(&cur, &s0); ns1 = iso_line(&tri_al, &s1);
    vb = grab(2*itf.n, sizeof(double));
    for (i = 0; i < itf.n; i++) {       /* poly is free to move: velocity of the solid behind the layer */
        double w[3], b1; int e, j; const int *t;
        isif[itf.pt[i]] = 1;
        if (itf.mt[i] != Poly) continue;
        for (b1 = 3; b1 >= 0; b1 -= 0.5) {
            e = locate(&cur, itf.x[i] + b1*eta_width*itf.nx[i], itf.y[i] + b1*eta_width*itf.ny[i], w);
            if (e >= 0 && cur.mat[e] == Poly) break;
        }
        if (e < 0) continue;
        t = cur.t + 3*e;
        for (j = 0; j < 3; j++) { vb[2*i] += w[j]*(tri_al.x[t[j]]-cur.x[t[j]])/dt; vb[2*i+1] += w[j]*(tri_al.y[t[j]]-cur.y[t[j]])/dt; }
        if (itf.x[i] <= xlo + 1e-10 || itf.x[i] >= xhi - 1e-10) vb[2*i] = 0;
    }
    for (i = 0; i < itf.n; i++) {
        double nx = itf.nx[i], ny = itf.ny[i], a0, a1, v, relax, vx = vb[2*i], vy = vb[2*i+1];
        nd[itf.si[i]]->sol[xs] = nd[itf.ox[i]]->sol[xs] = vx; nd[itf.si[i]]->sol[ys] = nd[itf.ox[i]]->sol[ys] = vy;
        if (itf.x[i] <= xlo + 1e-10 || itf.x[i] >= xhi - 1e-10) { nx = 0; ny = ny < 0 ? -1 : 1; }     /* stay on the side wall */
        a0 = hit(ns0, s0, i, nx, ny, 20*eta_width); a1 = hit(ns1, s1, i, nx, ny, 20*eta_width + 3*itf.vel[i]*dt);
        if (a0 > 1e29 || a1 > 1e29) continue;
        /* follow the line; a remaining distance closes over the time the layer needs to move by its own width */
        relax = fmax(dt, eta_width * lam / fmax(itf.vel[i], 1e-30));
        v = (a1 - a0) / dt - (vx*nx + vy*ny) + (fresh ? 0 : a0 / relax);       /* silicon consumed */
        if (v < 0) v = 0;
        nd[itf.si[i]]->sol[xs] = vx + v*nx; nd[itf.si[i]]->sol[ys] = vy + v*ny;
        nd[itf.ox[i]]->sol[xs] = vx - (lam-1)*v*nx; nd[itf.ox[i]]->sol[ys] = vy - (lam-1)*v*ny;
    }
    free(s0); free(s1);
    /* everything above the silicon moves with the material */
    {
        static int im[3] = { Sxx, Syy, Sxy };
        for (k = 0; k < 3; k++) add_impurity(im[k], 0.0, -1);
    }
    for (i = 0; i < nn; i++) {
        double w[3]; int e; const int *t;
        if (nd[i]->mater == Si && !isif[pt_nd(i)]) continue;
        e = locate(&cur, (double)xcord(pt_nd(i)), (double)ycord(pt_nd(i)), w);
        if (e < 0) continue;
        t = cur.t + 3*e;
        if (nd[i]->mater != Si && !(isif[pt_nd(i)] && (nd[i]->mater == SiO2 || nd[i]->mater == Poly)) && node_mat(i, Si) < 0) {      /* also gas nodes: a point moves with its first node */
            double vx = 0, vy = 0;
            for (k = 0; k < 3; k++) { vx += w[k]*(tri_al.x[t[k]]-cur.x[t[k]]); vy += w[k]*(tri_al.y[t[k]]-cur.y[t[k]]); }
            if ((double)xcord(pt_nd(i)) <= xlo + 1e-10 || (double)xcord(pt_nd(i)) >= xhi - 1e-10) vx = 0;
            vx /= dt; vy /= dt;
            if (nd[i]->mater == Poly) {         /* inside the layer: as the solid behind it */
                double d = 3*eta_width; int j;
                for (j = 0; j < itf.n; j++) if (itf.mt[j] == Poly) { double q = hypot(itf.x[j] - xcord(pt_nd(i)), itf.y[j] - ycord(pt_nd(i))); if (q < d) { d = q; vx = vb[2*j]; vy = vb[2*j+1]; } }
            }
            nd[i]->sol[xs] = vx; nd[i]->sol[ys] = vy;
        }
        if (nd[i]->mater != Si && nd[i]->mater != GAS) {
            nd[i]->sol[imptosol[Sxx]] = tri_al.dx[e] - tri_al.p[e]; nd[i]->sol[imptosol[Syy]] = tri_al.dy[e] - tri_al.p[e]; nd[i]->sol[imptosol[Sxy]] = tri_al.dxy[e];
        }
    }
    free(isif); free(vb);
    if (getenv("SUPREM4_ETA_DIAG"))
        fprintf(stderr, "[eta] t %.6g dt %.4g: %d steps, %d Newton, %d mechanical, offset %.3g nm, largest pressure %.3g dyn/cm2, area error %.2e\n",
                total, dt, inf.steps, inf.newton, inf.mech, 1e7*off, inf.pmax, inf.area_err);
    return 0;
}
