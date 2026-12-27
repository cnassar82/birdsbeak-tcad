/* Five-stream dopant diffusion (method five.stream): explicit dopant-interstitial (AI) and dopant-vacancy (AV)
 * pairs with their own continuity equations and reaction rates.  diffuse/fivestream.c; experimental. */
#ifndef SUPREM_FIVESTREAM_H
#define SUPREM_FIVESTREAM_H

#define N_FIVE 4                        /* dopants with pair species: As, P, Sb, B */
#define IS_PAIR(A) ((A) >= AsI && (A) <= BV)

/* one mechanism (interstitial or vacancy) of one dopant */
struct pair_par {
    double k0, kE;      /* pairing constant [AX] / ([A][X]) = k0 exp(kE/kT), cm3 and eV (kE > 0: bound) */
    double rc, Eb;      /* A + X -> AX: capture radius (cm), barrier (eV) */
    double rrc, rEb;    /* AX + opposite defect -> A: capture radius (cm), barrier (eV) */
};
extern struct pair_par five_par[2][N_FIVE];     /* [which(I)|which(V)][As, P, Sb, B] */

extern int five_on(void);
extern void five_register(void);
extern void five_card(int defect, int imp, struct par_str *param);
extern void five_species(void);
extern void five_mask(int imp, double temp, double *idf, double *vdf, double *iprt, double *vprt);
extern void five_assemble(struct call_str *cs);
extern void five_start(double temp, int equilibrium, int cont);
extern void five_mark_regrown(const char *grow);
extern double five_loop_se(int i, double s311_v, double sloop_v);
extern void five_reset_loops(void);
extern void five_ramp(double told, double tnew, double *n);
extern double five_cluster_switch(int i, double from, double to, double dpsi);   /* active.c */
extern int  five_time_val();
#endif
