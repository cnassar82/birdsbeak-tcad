/* fivestream.c - five-stream dopant diffusion (method five.stream), experimental.
 *
 * S. T. Dunham, J. Electrochem. Soc. 139, 2628 (1992), as written in C. Hollauer, "Modeling of Thermal Oxidation
 * and Stress Effects", TU Wien 2007, Sec. 4.1.  Species: substitutional dopant A, pairs AI and AV, defects I and V.
 *
 *      A  + I <-> AI   R1 = k1 (A I  - AI / KI)               KI, KV: pairing constants, cm3
 *      A  + V <-> AV   R2 = k2 (A V  - AV / KV)
 *      AI + V <-> A    R3 = k3 (AI V - KI A I*V*)             I*, V*: equilibrium at the local n/ni
 *      AV + I <-> A    R4 = k4 (AV I - KV A I*V*)
 *      AI + AV <-> 2A  R5 = k5 (AI AV - KI KV A^2 I*V*)
 *      I  + V <-> 0    SUPREM's Icoupling / Vcoupling
 *
 *      dAI/dt = -div J_AI + R1 - R3 - R5       dI/dt = -div J_I - R1 - R4 - R_IV
 *      dAV/dt = -div J_AV + R2 - R4 - R5       dV/dt = -div J_V - R2 - R3 - R_IV
 *      dC /dt = -div J_AI - div J_AV           C = A + AI + AV + inactive dopant
 *
 * The signs follow from the reactions.  The thesis prints (4.8) with +R5 +2 R4 and (4.9), (4.10) with +R1, +R2:
 * with those neither the dopant nor the difference of interstitials and vacancies is conserved.
 *
 * SUPREM keeps the total C in the dopant's own field: implants, segregation, activation and output stay as they
 * are, and the dose is conserved exactly, whatever the pairs do.  A = active(C) - AI - AV.
 *
 * Fluxes: with u = AI / (KI I*), J_AI = -D(n) (grad u + z u grad psi / kT), D(n) the dopant's interstitial
 * diffusivity.  At local pairing equilibrium u = A I / I*, SUPREM's two.dim flux; this fixes the pair diffusivity
 * to D(n) / (KI I*).
 *
 * Rates: k = 4 pi rc D exp(-Eb/kT) with the diffusivities of the two partners.  The barrier of the pairing reactions
 * (pair.bar) holds for the defect charge states the dopant ion does not attract; attracted ones (I-, V-, V= for donors,
 * I+, V+ for acceptors) pair without it (capture()).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "global.h"
#include "constant.h"
#include "geom.h"
#include "impurity.h"
#include "defect.h"
#include "material.h"
#include "diffuse.h"
#include "matrix.h"
#include "fivestream.h"

#define PAIR_K 1.0e3                    /* 1/s, holds unused pair rows at 1 cm-3 */

static const int dop[N_FIVE] = { As, P, Sb, B };
static const int pairs[2][N_FIVE] = { { AsI, PI_, SbI, BI }, { AsV, PV, SbV, BV } };    /* [0] interstitial, [1] vacancy */
static const int defect[2] = { I, V };

struct pair_par five_par[2][N_FIVE];
static int fresh = 0;                   /* pair fields were created and not filled yet */

/* Silicon that just regrew from an amorphous layer (diffuse/sper.c) starts its anneal with the defects at thermal
 * equilibrium (five_start).  Until then it is marked by empty point-defect fields: V < 0.5 cm-3 is strictly below
 * the solver floor (1.0 cm-3), so normal depleted silicon never collides with it.  The mark stays with the node
 * through renumbering, remeshing, a skipped low-temperature step and a saved structure; free interstitials of a
 * later implant add to it. */
#define V_REGROWN 0.5

void five_mark_regrown(const char *grow)
{
    extern double last_temp;
    int i, d, m;
    if (!five_on()) return;
    /* Ensure I and V fields exist even if SPER ran in a skipped low-T step before the first diffuse card. */
    if (imptosol[I] == -1 || imptosol[V] == -1) {
        init_pseudo(last_temp != 0.0 ? last_temp : 1173.0);
        get_defaults(0);
    }
    for (i = 0; i < nn; i++) if (grow[i]) {
        for (m = 0; m < 2; m++) if (imptosol[defect[m]] != -1) nd[i]->sol[imptosol[defect[m]]] = 0;
        for (d = 0; d < N_FIVE; d++) for (m = 0; m < 2; m++)
            if (imptosol[pairs[m][d]] != -1) nd[i]->sol[imptosol[pairs[m][d]]] = 1;
    }
}

static int is_regrown(int i)
{
    return imptosol[V] != -1 && nd[i]->mater == Si && nd[i]->sol[imptosol[V]] < V_REGROWN;
}

int five_on(void) { return methdata.defmodel == FIVESTR; }

static int slot(int imp)
{
    int d;
    for (d = 0; d < N_FIVE; d++) if (dop[d] == imp) return d;
    return -1;
}

void five_register(void)
{
    int d, m;
    for (d = 0; d < N_FIVE; d++) for (m = 0; m < 2; m++) {
        int s = pairs[m][d];
        impur[s].diff_coeff = NULL;
        impur[s].coupling = impur[s].boundary = impur[s].algebc = impur[s].active = impur[s].block_set = NULL;
        impur[s].time_val = five_time_val;
        LTE[s] = 0.01; ABE[s] = 1.0e5;
        five_par[m][d].k0 = five_par[m][d].kE = five_par[m][d].Eb = five_par[m][d].rEb = 0.0;
        five_par[m][d].rc = five_par[m][d].rrc = 5.0e-8;
    }
}

/* pair.* parameters of `interst silicon boron ...` and `vacancy silicon boron ...` */
void five_card(int def, int imp, struct par_str *param)
{
    int d = slot(imp), m = def == I ? 0 : 1;
    if (d < 0) return;
#define GET(field, name) if (is_specified(param, name)) five_par[m][d].field = get_float(param, name)
    GET(k0, "pair.0"); GET(kE, "pair.E"); GET(rc, "pair.rc"); GET(Eb, "pair.bar"); GET(rrc, "rec.rc"); GET(rEb, "rec.bar");
#undef GET
}

/* pairing constant KI(n) or KV(n) and its derivative with the potential: pair.0 exp(pair.E/kT), plus the
 * charge-resolved constants of full.cpl (`interst silicon boron neu.0= pos.0= ...`) when they are set */
static double pairing(int m, int d, double n, double temp, double *dpsi)
{
    int w = which(defect[m]), c;
    static const int q[MAXCHG] = { [CN] = 0, [CM] = 1, [CDM] = 2, [CTM] = 3, [CP] = -1, [CDP] = -2, [CTP] = -3 };
    double tot = 0, sum = 0, dt = 0, ds = 0, k = five_par[m][d].k0 * exp(five_par[m][d].kE / (kb * temp));
    for (c = 0; c < MAXCHG; c++) {
        double g = Dfrac[w][Si][c] * pow(n, q[c]), kc = Kcouple[w][Si][dop[d]][c];
        tot += g; dt += g * q[c]; sum += g * kc; ds += g * kc * q[c];
    }
    *dpsi = 0;
    if (sum > 0 && tot > 0) {
        k += sum / tot;
        *dpsi = (ds - sum * dt / tot) / tot / (kb * temp);
    }
    return k;
}

/* share of the defects that get over the pairing barrier, and its derivative with the potential: the charge states
 * attracted by the dopant ion pair without a barrier, the others with pair.bar.  1 without a barrier. */
static double capture(int m, int d, double n, double temp, double *dpsi)
{
    int w = which(defect[m]), c;
    static const int q[MAXCHG] = { [CN] = 0, [CM] = 1, [CDM] = 2, [CTM] = 3, [CP] = -1, [CDP] = -2, [CTP] = -3 };
    double bar = exp(-five_par[m][d].Eb / (kb * temp)), tot = 0, sum = 0, dt = 0, ds = 0;
    int attracted = IS_ACCEPTOR(dop[d]) ? -1 : 1;       /* sign of q (electrons on the defect) */
    *dpsi = 0;
    if (five_par[m][d].Eb == 0) return 1;
    for (c = 0; c < MAXCHG; c++) {
        double g = Dfrac[w][Si][c] * pow(n, q[c]), f = q[c] * attracted > 0 ? 1 : bar;
        tot += g; dt += g * q[c]; sum += g * f; ds += g * f * q[c];
    }
    if (tot <= 0) return bar;
    *dpsi = (ds - sum * dt / tot) / tot / (kb * temp);
    return sum / tot;
}

static int has_pairs(int m, int d)
{
    int c;
    if (five_par[m][d].k0 > 0) return 1;
    for (c = 0; c < MAXCHG; c++) if (Kcouple[which(defect[m])][Si][dop[d]][c] > 0) return 1;
    return 0;
}

/* before a diffuse card: create the pair fields of the dopants in the structure; without the model, or for a
 * dopant that left, give the bound defects back and drop the field */
void five_species(void)
{
    int d, m, i;
    for (d = 0; d < N_FIVE; d++) for (m = 0; m < 2; m++) {
        int s = pairs[m][d], k;
        if (five_on() && imptosol[dop[d]] != -1) {
            if (imptosol[s] == -1) { add_impurity(s, 1.0, -1); fresh = 1; }
        } else if (imptosol[s] != -1) {
            if ((k = imptosol[defect[m]]) != -1)
                for (i = 0; i < nn; i++) if (nd[i]->mater == Si) nd[i]->sol[k] += nd[i]->sol[imptosol[s]];
            lose_impurity(s);
        }
    }
    if (!five_on()) { fresh = 0; return; }
    if (IS_PSEUDO(I) || IS_PSEUDO(V)) panic("method five.stream needs time-dependent defects");
    printf("five-stream diffusion: experimental, pairing and reaction rates are not calibrated\n");
}

/* the dopant's own flux keeps what the pairs do not carry: other materials, and a mechanism without pairs */
void five_mask(int imp, double temp, double *idf, double *vdf, double *iprt, double *vprt)
{
    int d = slot(imp), i, no_i, no_v;
    if (d < 0) return;
    no_i = has_pairs(0, d); no_v = has_pairs(1, d);
    for (i = 0; i < nn; i++) if (nd[i]->mater == Si) {
        if (no_i) idf[i] = iprt[i] = 0;
        if (no_v) vdf[i] = vprt[i] = 0;
    }
}

enum { C_, AI_, AV_, I_, V_, PSI_, NVAR };

/* reaction r with derivatives dr, stoichiometry st[] (per unknown), weight = node area */
static void add_reaction(int i, double area, const int *sol, const int *st, double r, const double *dr)
{
    int row, col;
    for (row = 0; row < PSI_; row++) if (st[row]) {
        double w = st[row] * area;
        newb[sol[row]][i] += w * r;
        for (col = 0; col < NVAR; col++) if (dr[col] != 0) a[sol[row]][sol[col]][i] -= w * dr[col];
    }
}

/* length of the interfaces to another material at every silicon node (cm; 1 in one dimension) */
static double *interface_length(void)
{
    double *len = (double *)calloc((size_t)nn + 1, sizeof(double));
    int k, side;
    if (!len) panic("five.stream: out of memory");
    for (k = 0; k < bcnum; k++)
        for (side = 0; side < 2; side++)
            if (bval[k].mat[side] == Si && bval[k].mat[!side] != Si) len[bval[k].nx[side]] += bval[k].cpl;
    return len;
}

/* fluxes of the pairs (into the pair's row and the dopant's row) and all reactions; called once per do_setup */
void five_assemble(struct call_str *cs)
{
    int d, m, i, is = imptosol[I], vs = imptosol[V], ps = imptosol[Psi];
    double *idf, *vdf, *iprt, *vprt, *val, *lval, *sq, *dval[MAXIMP], *zero, *dp, *dpsi, *K[2], *dK[2], *Dp[2], *dDp[2];
    double *itf = interface_length(), *ks[2], *dks[2];
    double kT = kb * cs->temp;

    idf = salloc(double, nn + 1); vdf = salloc(double, nn + 1); iprt = salloc(double, nn + 1); vprt = salloc(double, nn + 1);
    val = salloc(double, nn + 1); lval = salloc(double, nn + 1); sq = salloc(double, nn + 1);
    zero = salloc(double, nn + 1); dp = salloc(double, nn + 1); dpsi = salloc(double, nn + 1);
    for (m = 0; m < 2; m++) {
        K[m] = salloc(double, nn + 1); dK[m] = salloc(double, nn + 1);
        Dp[m] = salloc(double, nn + 1); dDp[m] = salloc(double, nn + 1);
        ks[m] = salloc(double, nn + 1); dks[m] = salloc(double, nn + 1);
    }
    for (i = 0; i < nn; i++) zero[i] = 0;

    for (d = 0; d < N_FIVE; d++) {
        int ss = imptosol[dop[d]], sol[NVAR], on[2];
        double sign = (IS_ACCEPTOR(dop[d]) ? -1.0 : 1.0) / kT, k1[2], k3[2];
        if (ss == -1) continue;
        sol[C_] = ss; sol[AI_] = imptosol[pairs[0][d]]; sol[AV_] = imptosol[pairs[1][d]];
        sol[I_] = is; sol[V_] = vs; sol[PSI_] = ps;
        if (sol[AI_] == -1 || sol[AV_] == -1) panic("five.stream: pair field missing");
        impur[dop[d]].diff_coeff(cs->temp, cs->new, equil, noni, idf, vdf, iprt, vprt);

        for (m = 0; m < 2; m++) {
            int s = sol[AI_ + m], x = m ? vs : is;
            double *df = m ? vdf : idf, *pr = m ? vprt : iprt;
            const struct pair_par *q = &five_par[m][d];
            on[m] = has_pairs(m, d);
            k1[m] = 4 * PI * q->rc * Di(defect[m], Si);           /* times capture(), below */
            k3[m] = 4 * PI * q->rrc * exp(-q->rEb / kT);          /* times the diffusivities, below */
            for (i = 0; i < nn; i++) {
                double c;
                if (nd[i]->mater != Si || !on[m]) {
                    df[i] = pr[i] = K[m][i] = dK[m][i] = Dp[m][i] = dDp[m][i] = dp[i] = dpsi[i] = ks[m][i] = dks[m][i] = 0;
                    val[i] = sq[i] = 1; lval[i] = 0;
                    a[s][s][i] += PAIR_K * cs->nco[i];
                    newb[s][i] += PAIR_K * cs->nco[i] * (1.0 - cs->new[s][i]);
                    continue;
                }
                K[m][i] = pairing(m, d, noni[i], cs->temp, &dK[m][i]);
                c = 1 / (K[m][i] * equil[x][i]);
                Dp[m][i] = df[i] * c;
                dDp[m][i] = (pr[i] - df[i] * (dK[m][i] / K[m][i] + dequ[x][i] / equil[x][i])) * c;
                /* pairs reaching an interface come apart there at the rate they arrive, D_pair / rc, without the
                 * bulk barrier; K x that rate is the way back (same equilibrium as in the bulk) */
                if (q->rc > 0.0) {
                    ks[m][i] = itf[i] * df[i] / (equil[x][i] * q->rc);
                    dks[m][i] = itf[i] * (pr[i] - df[i] * dequ[x][i] / equil[x][i]) / (equil[x][i] * q->rc);
                } else {
                    ks[m][i] = dks[m][i] = 0.0;
                }
                val[i] = cs->new[s][i] * c;
                lval[i] = log(val[i] > 0 ? val[i] : 1e-300);
                sq[i] = sqrt(val[i] > 0 ? val[i] : 0);
                dp[i] = c;
                dpsi[i] = -val[i] * (dK[m][i] / K[m][i] + dequ[x][i] / equil[x][i]);
            }
            if (!on[m]) continue;
            dval[s] = dp; dval[is] = dval[vs] = zero; dval[ps] = dpsi;
            chrg_block_set(s, s, df, pr, val, lval, sq, dval, cs->new[ps], sign);
            chrg_block_set(ss, s, df, pr, val, lval, sq, dval, cs->new[ps], sign);
        }

        for (i = 0; i < nn; i++) {
            double ar = cs->nco[i], ai, av, ci, cv, A, dA[NVAR], dr[NVAR], IV, dIV, k, r;
            int c;
            if (nd[i]->mater != Si || ar <= 0) continue;
            ci = cs->new[is][i]; cv = cs->new[vs][i];
            ai = on[0] ? cs->new[sol[AI_]][i] : 0; av = on[1] ? cs->new[sol[AV_]][i] : 0;
            A = cs->newa[ss][i] - ai - av;
            dA[C_] = dact[ss][ss][i]; dA[AI_] = on[0] ? -1 : 0; dA[AV_] = on[1] ? -1 : 0;
            dA[I_] = dact[ss][is] ? dact[ss][is][i] : 0; dA[V_] = dact[ss][vs] ? dact[ss][vs][i] : 0;
            dA[PSI_] = dact[ss][ps] ? dact[ss][ps][i] : 0;
            if (A < 0.0) {
                A = 0.0;
                for (c = 0; c < NVAR; c++) dA[c] = 0.0;
            }
            IV = equil[is][i] * equil[vs][i];
            dIV = dequ[is][i] * equil[vs][i] + equil[is][i] * dequ[vs][i];

            if (on[0]) {                                        /* A + I <-> AI */
                static const int st[NVAR] = { 0, 1, 0, -1, 0, 0 };
                double dk, f1 = A * ci - ai / K[0][i];
                k = k1[0] * capture(0, d, noni[i], cs->temp, &dk) + ks[0][i] / ar;
                r = k * f1;
                for (c = 0; c < NVAR; c++) dr[c] = k * ci * dA[c];
                dr[I_] += k * A; dr[AI_] -= k / K[0][i];
                dr[PSI_] += k * ai / (K[0][i] * K[0][i]) * dK[0][i] + (k1[0] * dk + dks[0][i] / ar) * f1;
                add_reaction(i, ar, sol, st, r, dr);
            }
            if (on[1]) {                                        /* A + V <-> AV */
                static const int st[NVAR] = { 0, 0, 1, 0, -1, 0 };
                double dk, f2 = A * cv - av / K[1][i];
                k = k1[1] * capture(1, d, noni[i], cs->temp, &dk) + ks[1][i] / ar;
                r = k * f2;
                for (c = 0; c < NVAR; c++) dr[c] = k * cv * dA[c];
                dr[V_] += k * A; dr[AV_] -= k / K[1][i];
                dr[PSI_] += k * av / (K[1][i] * K[1][i]) * dK[1][i] + (k1[1] * dk + dks[1][i] / ar) * f2;
                add_reaction(i, ar, sol, st, r, dr);
            }
            if (on[0] && k3[0] > 0) {                           /* AI + V <-> A */
                static const int st[NVAR] = { 0, -1, 0, 0, -1, 0 };
                double f3 = ai * cv - K[0][i] * A * IV;
                k = k3[0] * (Di(V, Si) + Dp[0][i]);
                r = k * f3;
                for (c = 0; c < NVAR; c++) dr[c] = -k * K[0][i] * IV * dA[c];
                dr[AI_] += k * cv; dr[V_] += k * ai;
                dr[PSI_] += k3[0] * dDp[0][i] * f3 - k * A * (K[0][i] * dIV + dK[0][i] * IV);
                add_reaction(i, ar, sol, st, r, dr);
            }
            if (on[1] && k3[1] > 0) {                           /* AV + I <-> A */
                static const int st[NVAR] = { 0, 0, -1, -1, 0, 0 };
                double f4 = av * ci - K[1][i] * A * IV;
                k = k3[1] * (Di(I, Si) + Dp[1][i]);
                r = k * f4;
                for (c = 0; c < NVAR; c++) dr[c] = -k * K[1][i] * IV * dA[c];
                dr[AV_] += k * ci; dr[I_] += k * av;
                dr[PSI_] += k3[1] * dDp[1][i] * f4 - k * A * (K[1][i] * dIV + dK[1][i] * IV);
                add_reaction(i, ar, sol, st, r, dr);
            }
            if (on[0] && on[1] && k3[0] > 0 && k3[1] > 0) {     /* AI + AV <-> 2A */
                static const int st[NVAR] = { 0, -1, -1, 0, 0, 0 };
                double KK = K[0][i] * K[1][i], k3m = sqrt(k3[0] * k3[1]);
                double f5 = ai * av - KK * A * A * IV;
                k = k3m * (Dp[0][i] + Dp[1][i]);
                r = k * f5;
                for (c = 0; c < NVAR; c++) dr[c] = -2 * k * KK * A * IV * dA[c];
                dr[AI_] += k * av; dr[AV_] += k * ai;
                dr[PSI_] += k3m * (dDp[0][i] + dDp[1][i]) * f5
                          - k * A * A * (KK * dIV + (dK[0][i] * K[1][i] + K[0][i] * dK[1][i]) * IV);
                add_reaction(i, ar, sol, st, r, dr);
            }
        }
    }
    free(idf); free(vdf); free(iprt); free(vprt); free(val); free(lval); free(sq); free(zero); free(dp); free(dpsi);
    for (m = 0; m < 2; m++) { free(K[m]); free(dK[m]); free(Dp[m]); free(dDp[m]); free(ks[m]); free(dks[m]); }
    free(itf);
}

/* time terms of a pair field: area x dC/dt with the new area, so silicon consumed by an oxide takes its pairs
 * along (the dopant's own terms, film_exchange.c, move the total) */
int five_time_val(int s, double *rhsnm, struct call_str *cs)
{
    int i;
    double t1, t2 = 0, t3 = 0, gam;
    if (cs->type == BDF) {
        gam = cs->old_del / (cs->new_del + cs->old_del);
        t1 = (2.0 - gam) / cs->new_del;
        t2 = 1.0 / gam / cs->new_del;
        t3 = (1.0 - gam) * (1.0 - gam) / gam / cs->new_del;
    } else
        t1 = (cs->type == TR ? 2.0 : 1.0) / cs->new_del;
    for (i = 0; i < nn; i++) {
        double r = newb[s][i];
        if (cs->type == TR) r += oldb[s][i];
        if (cs->type == BDF) r -= cs->nco[i] * (t1 * cs->new[s][i] - t2 * cs->mid[s][i] + t3 * cs->old[s][i]);
        else r -= cs->nco[i] * t1 * (cs->new[s][i] - cs->old[s][i]);
        rhs[s][i] = r;
        rhsnm[s] += r * r;
        a[s][s][i] += cs->nco[i] * t1;
        if (a[s][s][i] == 0.0) a[s][s][i] = 1.0;
    }
    return 0;
}

/* share of the interstitials, vacancies and active dopants of one node: free defects X[2] and pairs at local
 * equilibrium with every sum kept.  keep_free: X[] is given (equilibrium wafer), only the pairs follow */
static void partition(int i, double temp, int keep_free)
{
    double K[2][N_FIVE], Ca[N_FIVE], X[2], tot[2], dum;
    int d, m, it, xs[2];
    for (m = 0; m < 2; m++) { xs[m] = imptosol[defect[m]]; X[m] = tot[m] = nd[i]->sol[xs[m]]; }
    for (d = 0; d < N_FIVE; d++) {
        int ss = imptosol[dop[d]];
        Ca[d] = ss == -1 ? 0 : olda[ss][i];
        for (m = 0; m < 2; m++) {
            K[m][d] = ss == -1 || !has_pairs(m, d) ? 0 : pairing(m, d, noni[i], temp, &dum);
            if (K[m][d] > 0) tot[m] += nd[i]->sol[imptosol[pairs[m][d]]];
        }
    }
    if (!keep_free) for (it = 0; it < 200; it++) {
        double change = 0;
        for (m = 0; m < 2; m++) {
            double lo = 0, hi = tot[m], x = X[m];
            int k;
            for (k = 0; k < 60; k++) {
                double f, mid_ = lo > 0 && hi / lo > 4 ? sqrt(lo * hi) : 0.5 * (lo + hi);
                for (f = mid_, d = 0; d < N_FIVE; d++)
                    f += K[m][d] * mid_ * Ca[d] / (1 + K[m][d] * mid_ + K[1-m][d] * X[1-m]);
                if (f > tot[m]) hi = mid_; else lo = mid_;
            }
            X[m] = 0.5 * (lo + hi);
            change = fmax(change, fabs(X[m] - x) / (X[m] + 1));
        }
        if (change < 1e-12) break;
    }
    for (m = 0; m < 2; m++) {
        double bound = 0;
        for (d = 0; d < N_FIVE; d++) if (K[m][d] > 0) {
            int ps = imptosol[pairs[m][d]];
            double p = K[m][d] * X[m] * Ca[d] / (1 + K[m][d] * X[m] + K[1-m][d] * X[1-m]);
            if (p < 1) p = 1;
            nd[i]->sol[ps] = p;
            if (new[ps]) new[ps][i] = p;
            bound += p;
        }
        if (!keep_free) {
            double xf = tot[m] - bound > 1 ? tot[m] - bound : 1;
            nd[i]->sol[xs[m]] = xf;
            if (new[xs[m]]) new[xs[m]][i] = xf;
        }
    }
}

/* Connected-pocket dislocation loop classifier (Sentaurus LoopEvolution Eqs. 327, 330, 331).
 * Computed at the start of an anneal in five_start() so every node in a connected damage pocket
 * shares one spatially uniform Gibbs-Thomson equilibrium supersaturation S_loop (no node-to-node
 * positive-feedback pileup, and dissolving loops never revert to {311} during the anneal and its
 * `continue` cards).  loop_cpeak: {311} peak of the pocket, 0 outside, -1 outside silicon. */
static double *loop_wd = NULL;
static double *loop_wc = NULL;
static double *loop_cpeak = NULL;
static struct nd_str **loop_nd = NULL;  /* the nodes the classes belong to, and where they are */
static double *loop_x = NULL, *loop_y = NULL;
static int loop_nn = 0;

static void loop_place(void)
{
    int i;
    free(loop_nd); free(loop_x); free(loop_y);
    loop_nd = (struct nd_str **) calloc(nn, sizeof *loop_nd);
    loop_x = (double *) calloc(nn, sizeof(double));
    loop_y = (double *) calloc(nn, sizeof(double));
    if (!loop_nd || !loop_x || !loop_y) panic("five.stream: out of memory");
    for (i = 0; i < nn; i++) {
        loop_nd[i] = nd[i];
        loop_x[i] = pt[nd[i]->pt]->cord[0];
        loop_y[i] = mode == ONED ? 0 : pt[nd[i]->pt]->cord[1];
    }
    loop_nn = nn;
}

/* the mesh was renumbered or changed during an anneal: every silicon node takes the classes of the nearest old one
 * (they are uniform in a pocket).  Classifying again would use the half-dissolved {311} peak. */
static void loop_remap(void)
{
    double *wd = (double *) calloc(nn, sizeof(double)), *wc = (double *) calloc(nn, sizeof(double));
    double *cp = (double *) calloc(nn, sizeof(double));
    int i, j, any = 0;
    if (!wd || !wc || !cp) panic("five.stream: out of memory");
    for (j = 0; j < loop_nn; j++) if (loop_cpeak[j] > 0) any = 1;
    if (any) for (i = 0; i < nn; i++) if (nd[i]->mater == Si) {
        double x = pt[nd[i]->pt]->cord[0], y = mode == ONED ? 0 : pt[nd[i]->pt]->cord[1], best = 1e300;
        int k = -1;
        if (i < loop_nn && loop_nd[i] == nd[i] && loop_cpeak[i] >= 0) k = i;
        else for (j = 0; j < loop_nn; j++) if (loop_cpeak[j] >= 0) {
            double dx = loop_x[j] - x, dy = loop_y[j] - y, r = dx * dx + dy * dy;
            if (r < best) { best = r; k = j; }
        }
        if (k >= 0) { wd[i] = loop_wd[k]; wc[i] = loop_wc[k]; cp[i] = loop_cpeak[k]; }
    }
    for (i = 0; i < nn; i++) if (nd[i]->mater != Si) cp[i] = -1;
    free(loop_wd); free(loop_wc); free(loop_cpeak);
    loop_wd = wd; loop_wc = wc; loop_cpeak = cp;
    loop_place();
}

static int loop_moved(void)
{
    int i;
    if (loop_nn != nn) return 1;
    for (i = 0; i < nn; i++) if (loop_nd[i] != nd[i]) return 1;
    return 0;
}

static int uf_find(int *par, int x)
{
    while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; }
    return x;
}

void five_reset_loops(void)
{
    free(loop_wd); free(loop_wc); free(loop_cpeak);
    free(loop_nd); free(loop_x); free(loop_y);
    loop_wd = loop_wc = loop_cpeak = loop_x = loop_y = NULL;
    loop_nd = NULL;
    loop_nn = 0;
}

static void five_loop_init(void)
{
    extern double loop_dmin, loop_cmin, sloop_0;
    int i, t, j, k, c3 = imptosol[I311], ds = imptosol[DAM];
    int *par;
    double *cmax, *dmax, cthr;

    five_reset_loops();
    if (!five_on() || sloop_0 <= 0.0 || c3 < 0 || nn <= 0) return;

    loop_wd = (double *) calloc(nn, sizeof(double));
    loop_wc = (double *) calloc(nn, sizeof(double));
    loop_cpeak = (double *) calloc(nn, sizeof(double));
    loop_place();

    par = (int *) malloc(nn * sizeof(int));
    cmax = (double *) calloc(nn, sizeof(double));
    dmax = (double *) calloc(nn, sizeof(double));
    cthr = (loop_cmin > 0.0) ? 1.0e-3 * loop_cmin : 1.0e16;
    if (cthr < 1.0e16) cthr = 1.0e16;

    for (i = 0; i < nn; i++) {
        par[i] = i;
        if (nd[i]->mater == Si) {
            double ci = nd[i]->sol[c3];
            double dm = (ds >= 0) ? nd[i]->sol[ds] : 0.0;
            if (ci > 0.0) cmax[i] = ci;
            if (dm > 0.0) dmax[i] = dm;
        }
    }
    for (t = 0; t < ne; t++) {
        int v[3], nv = 0;
        for (j = 0; j < num_vert(t); j++) {
            int p = tri[t]->nd[j];
            if (p >= 0 && p < nn && nd[p]->mater == Si && cmax[p] > cthr)
                v[nv++] = p;
        }
        for (j = 0; j < nv; j++) {
            for (k = j + 1; k < nv; k++) {
                int r1 = uf_find(par, v[j]), r2 = uf_find(par, v[k]);
                if (r1 != r2) {
                    par[r2] = r1;
                    if (cmax[r2] > cmax[r1]) cmax[r1] = cmax[r2];
                    if (dmax[r2] > dmax[r1]) dmax[r1] = dmax[r2];
                }
            }
        }
    }
    for (i = 0; i < nn; i++) {
        int r;
        double wd = 0.0, wc = 0.0, cm, dm;
        if (nd[i]->mater != Si) { loop_cpeak[i] = -1; continue; }
        if (cmax[i] <= cthr) continue;
        r = uf_find(par, i);
        cm = cmax[r]; dm = dmax[r];
        if (loop_dmin > 0.0 && dm > 0.0) {
            double z = (dm - loop_dmin) / (0.15 * loop_dmin);
            wd = z > 40.0 ? 1.0 : (z < -40.0 ? 0.0 : 1.0 / (1.0 + exp(-z)));
        }
        if (loop_cmin > 0.0 && cm > 0.0) {
            double z = (cm - loop_cmin) / (0.15 * loop_cmin);
            wc = z > 40.0 ? 1.0 : (z < -40.0 ? 0.0 : 1.0 / (1.0 + exp(-z)));
        }
        loop_wd[i] = wd;
        loop_wc[i] = wc;
        loop_cpeak[i] = cm;
    }
    free(par); free(cmax); free(dmax);
}

double five_loop_se(int i, double s311_v, double sloop_v)
{
    extern double loop_cmin;
    double wd, wc, w, se_t1, se_loop;
    if (!five_on() || sloop_v <= 0.0) return s311_v;
    if (loop_wd && (i == 0 || i >= loop_nn || loop_nd[i] != nd[i]) && loop_moved()) loop_remap();
    if (!loop_wd || i < 0 || i >= loop_nn) return s311_v;
    wd = loop_wd[i];
    wc = loop_wc[i];
    w = (wd > wc) ? wd : wc;
    if (w <= 0.0) return s311_v;
    /* Type-II EOR loops (wd -> 1, narrow a/c damage band): se = sloop_v.
     * Type-I sub-threshold high-dose loops (wc -> 1, wd -> 0): larger retained interstitial
     * dose yields larger loops and lower Gibbs-Thomson supersaturation se_t1 = sloop_v^(cmin/cpeak). */
    se_t1 = sloop_v;
    if (loop_cmin > 0.0 && loop_cpeak[i] > loop_cmin && sloop_v > 1.0)
        se_t1 = pow(sloop_v, loop_cmin / loop_cpeak[i]);
    se_loop = se_t1 * (1.0 - wd) + sloop_v * wd;
    return s311_v * (1.0 - w) + se_loop * w;
}

/* start of a diffuse card, after the defects are initialised (start_step): the pairing reactions are fast
 * against the first time step, so the pairs start at local equilibrium with the defects of the node.  A `continue`
 * card keeps its pairs and loops; only silicon that regrew since the last one starts afresh. */
void five_start(double temp, int equilibrium, int cont)
{
    extern int arr_alloc_nn, act_kinetic;
    extern double act_dt;
    int i, j, d, m, any = 0, is = imptosol[I], vs = imptosol[V], save_kin = act_kinetic;
    double save_dt = act_dt;
    if (!five_on() || nn > arr_alloc_nn) return;
    cont = cont && !fresh;
    if (!cont || !loop_wd) five_loop_init();
    else if (loop_moved()) loop_remap();
    else loop_place(); /* refresh coordinates after mesh motion (e.g. oxidation) */
    for (i = 0; i < nn; i++) any |= is_regrown(i);
    if (cont && !any) return;
    /* Recompute olda and noni from the post-init_dev state with kinetic activation at act_dt = 0,
     * matching what the first time step will see (start_step's earlier olda used act_kinetic = 0
     * and pre-init_dev Psi, which caused a huge step-1 jump when act.tau or high pair.E was active). */
    for (j = 0; j < n_imp; j++)
        for (i = 0; i < nn; i++) old[j][i] = nd[i]->sol[j];
    act_kinetic = 1;
    act_dt = 0.0;
    get_active(TRUE, (float)temp, old, net, NULL, olda, equil, dequ);
    act_kinetic = save_kin;
    act_dt = save_dt;
    for (i = 0; i < nn; i++) if (nd[i]->mater == Si) {
        /* Sentaurus diffPreProcess (Eq. 381-382): regrown silicon starts with I and V at thermal equilibrium for the
         * local n/ni after the regrowth, not with the vacancy deficit the doping had before the implant.
         * Free interstitials x from an implant after regrowth are added conservatively on top of the equilibrium pool. */
        if (is_regrown(i)) {
            double x = nd[i]->sol[is] > V_REGROWN ? nd[i]->sol[is] : 0;       /* of an implant after the regrowth */
            nd[i]->sol[is] = equil[is][i];
            nd[i]->sol[vs] = equil[vs][i];
            if (new[is]) new[is][i] = nd[i]->sol[is];
            if (new[vs]) new[vs][i] = nd[i]->sol[vs];
            for (d = 0; d < N_FIVE; d++) for (m = 0; m < 2; m++) {
                int ps = imptosol[pairs[m][d]];
                if (ps >= 0) { nd[i]->sol[ps] = 1.0; if (new[ps]) new[ps][i] = 1.0; }
            }
            partition(i, temp, 1);
            if (x > 0.0) {
                nd[i]->sol[is] += x;
                if (new[is]) new[is][i] = nd[i]->sol[is];
                partition(i, temp, 0);
            }
        } else if (!cont)
            partition(i, temp, equilibrium);
    }
    fresh = 0;
}
/* a temperature step moves the equilibrium part of the pairs with I*, V* and the pairing constants, as
 * ramp_track_defects does for the free defects; the excess stays */
void five_ramp(double told, double tnew, double *n)
{
    extern int active_sol_of(int);
    extern double act_tau0[], act_thresh[];
    int i, m, d;
    double *e[2][2], *dq, dum;
    if (!five_on()) return;
    dq = salloc(double, nn);
    for (m = 0; m < 2; m++) for (i = 0; i < 2; i++) e[m][i] = salloc(double, nn);
    comp_intparam(told); comp_vacparam(told);
    for (m = 0; m < 2; m++) get_Cstar(defect[m], nn, told, n, e[m][0], dq);
    comp_intparam(tnew); comp_vacparam(tnew);
    for (m = 0; m < 2; m++) get_Cstar(defect[m], nn, tnew, n, e[m][1], dq);
    for (d = 0; d < N_FIVE; d++) for (m = 0; m < 2; m++) {
        int ss = imptosol[dop[d]], s = imptosol[pairs[m][d]], ja = active_sol_of(dop[d]);
        if (ss == -1 || s == -1 || !has_pairs(m, d)) continue;
        for (i = 0; i < nn; i++) if (nd[i]->mater == Si) {
            /* active concentration at the last solution (kinetic stored active when act.tau is on,
             * avoiding uninitialized zero newa on continue cards at a new temperature) */
            double act, c = nd[i]->sol[s], q0, q1, Kv;
            if (act_tau0[dop[d]] > 0.0 && ja >= 0) {
                act = nd[i]->sol[ja];
                if (act < act_thresh[dop[d]]) act = fmin(nd[i]->sol[ss], act_thresh[dop[d]]);
            } else if (newa[ss] && newa[ss][i] > 0.0) {
                act = newa[ss][i];
            } else if (ja >= 0 && nd[i]->sol[ja] > 0.0) {
                act = nd[i]->sol[ja];
            } else {
                act = nd[i]->sol[ss];
            }
            Kv = pairing(m, d, n[i], told, &dum) * e[m][0][i]; q0 = act * Kv / (1 + Kv);
            Kv = pairing(m, d, n[i], tnew, &dum) * e[m][1][i]; q1 = act * Kv / (1 + Kv);
            if (q0 <= 0 || q1 <= 0) continue;
            nd[i]->sol[s] = c <= q0 ? c * q1 / q0 : q1 + (c - q0);
            if (new[s]) new[s][i] = nd[i]->sol[s];
        }
    }
    for (m = 0; m < 2; m++) for (i = 0; i < 2; i++) free(e[m][i]);
    free(dq);
}
