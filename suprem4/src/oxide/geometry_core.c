/*
 * Geometry core hook (M0 WP6, suprem4/doc/plan_m0_geometry_core.md).
 *
 * Always active when the executable was linked with the core library
 * (build_native64.py, the default); in a build without it (--no-geometry-core,
 * --legacy) this is a no-op.
 *
 * While active the core owns the topology: oxgrow skips SUPREM's DetectLoop,
 * grid_add and ChooseKillNodes; SUPREM still moves the points inside its
 * moving-mesh time step.
 *
 * At the start of every oxidation step the current structure is written,
 * the core checks it for geometric events (thin / crumb / gap / cavity of
 * size SUPREM4_CORE_DELTA um, default 1 nm) and for broken box-method
 * couplings (worst cot-sum below SUPREM4_CORE_MIN_COUPLING, default -0.5);
 * if needed it repairs the geometry, regenerates the mesh and transfers the
 * fields (dopant inventories conserved), and the result is reloaded exactly
 * like "structure infile=".  The velocity history slots of do_oxide()
 * (sol[MAXIMP-5], sol[MAXIMP-6]) are not in the file; at this point they equal
 * the current velocities, so they are restored from XVEL / YVEL.
 *
 * Test switches: SUPREM4_CORE_RELOAD_ONLY=1 (write and reload the structure
 * unchanged, no core call), SUPREM4_CORE_EVERY=N (force a regeneration every
 * N calls), SUPREM4_CORE_EVENT_DELTA (event size only, um; the motion
 * limit keeps SUPREM4_CORE_DELTA).
 * M1.5: after every etch and deposit (geometry_core_after_geometry, any
 * oxidation model) the structure goes through the core as well: local event
 * repair (slivers below delta), the M1.4 conforming pass (no negative
 * box coupling), the SUPREM contract.  SUPREM4_CORE_ETCH_DEPOSIT=0: off.
 * Other settings: SUPREM4_CORE_TMP (directory for the exchange files,
 * default "."), SUPREM4_CORE_FORCE_FIRST=1 (regenerate on the first call),
 * SUPREM4_CORE_HMAX, SUPREM4_CORE_SCALE (mesh size, read by the core).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include "half_clearance.h"
#include "suprem_options.h"
#include "global.h"
#include "constant.h"
#include "geom.h"
#include "dbaccess.h"
#include "material.h"
#include "impurity.h"

extern int suprem_core_oxidation_check(const char *in_path, const char *out_path, double delta_um,
				       double min_coupling, int force, char *msg, int msglen)
    __attribute__((weak));
extern int suprem_core_geometry_check(const char *in_path, const char *out_path, double delta_um,
				      char *msg, int msglen) __attribute__((weak));
extern int ig2_read(), ig2_write(), ig2_write_core(char *);
extern void suprem_core_set_param(const char *name, double value) __attribute__((weak));

static double env_double(const char *name, double dflt)
{
    const char *v = getenv(name);
    return (v && *v) ? atof(v) : dflt;
}

static int deck_max_points = -1; /* -1: unset (use SUPREM4_MAX_POINTS / default 25000); >=0: deck override */
void geometry_core_set_max_points(int n)
{
    deck_max_points = n < 0 ? 0 : n;
    if (suprem_core_set_param) suprem_core_set_param("max_points", (double)deck_max_points);
}
int geometry_core_get_max_points(void)
{
    const char *mpe;
    if (deck_max_points >= 0) return deck_max_points;
    mpe = getenv("SUPREM4_MAX_POINTS");
    return (mpe && *mpe) ? atoi(mpe) : 25000;
}
static void push_max_points_param(void)
{
    if (deck_max_points >= 0 && suprem_core_set_param)
	suprem_core_set_param("max_points", (double)deck_max_points);
}

/* (2026-12-02, audit C2) the core's state between calls (size reference, lazy-update quality,
 * parameters) belongs to one structure: a new structure (initialize, structure infile=) starts
 * from a clean state.  No-op without the core. */
extern void suprem_core_reset(void) __attribute__((weak));
static void silicide_reset(void);
void geometry_core_reset(void)
{
    silicide_reset();
    if (suprem_core_reset) suprem_core_reset();
    push_max_points_param();
}

static int requested = 0;
/* Ask for a regeneration at the next step (elements about to be squeezed). */
void geometry_core_request(void) { requested = 1; }

/* M1.2: the step SUPREM wants next (s), for the core's look-ahead removal */
void geometry_core_set_step(double dt)
{
    if (suprem_core_set_param) suprem_core_set_param("step_dt_s", dt);
}

/* M1.2 profile (SUPREM4_PROFILE=1): wall time of the phases of a step and
 * the step limits, printed by solve_time.  Measurement only. */
#include <time.h>
char prof_area_where[400];
int prof_fe_warm, prof_fe_cold, prof_fe_full;
double prof_core_write, prof_core_run, prof_core_read, prof_dt_area, prof_dt_coll, prof_dt_bp;
double prof_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* The geometry core is always on when the build has it (2026-12-10).  SUPREM4_GEOMETRY_CORE is no
 * longer read: the legacy mesh path it switched off was unmaintained (implants crashed in
 * find_surf).  Only a build without the core (build_native64.py --no-geometry-core / --legacy,
 * the pre-core reference) runs the legacy path. */
int geometry_core_on(void)
{
    return suprem_core_oxidation_check != NULL;
}

int geometry_core_enabled(void)
{
    const char *all = getenv("SUPREM4_CORE_ALL_MODELS");
    if (mode != TWOD || !geometry_core_on()) return 0;
    /* Only the oxidation models the core was validated for (M0: compress,
     * viscous).  Under the vertical model it replaced SUPREM's grid_add and
     * node removal unvalidated and changed the RIT devices (Vt by 60-90 mV,
     * m0_review_wp8.md 5b).  SUPREM4_CORE_ALL_MODELS=1: every model (test). */
    /* 2026-11-28: every model by default.  Under the vertical model the
     * interface sweeps through the (now graded, near-equilateral) silicon
     * mesh; without the core the moved nodes form slivers (RIT PMOS gate
     * oxidation: 51 -> 826 below 5 deg, then a diverging dopant solve).
     * With it: 11 slivers, gate oxide 142.6 A vs 141.2 A converged.
     * SUPREM4_CORE_ALL_MODELS=0 restores the old restriction. */
    if (all && *all && strcmp(all, "0") == 0)
        return oxide_model == O_ELASTIC || oxide_model == O_VISCOUS;
    return 1;
}

/* Returns 1 when the mesh was replaced (the caller must refactor). */
/* SUPREM4_CORE_DUMP_EVERY=N: keep every N-th input as core_in_<call>.str (diagnosis); else remove it */
static void core_keep_input(const char *in, int calls)
{
    int every = (int)env_double("SUPREM4_CORE_DUMP_EVERY", 0);
    if (every > 0 && calls % every == 0) {
	char keep[64];
	snprintf(keep, sizeof keep, "core_in_%05d.str", calls);
	if (rename(in, keep) != 0) unlink(in);
    } else unlink(in);
}

int geometry_core_step(void)
{
    static int calls = 0, warned = 0;
    char in[1024], out[1024], msg[4096];
    const char *dir;
    int rc, i, xv, yv, force;

    if (!geometry_core_enabled()) return 0;
    if (!suprem_core_oxidation_check) {
	return 0;
    }
    dir = getenv("SUPREM4_CORE_TMP");
    if (!dir || !*dir) dir = ".";
    snprintf(in, sizeof in, "%s/.geometry_core_in_%d.str", dir, (int)getpid());
    snprintf(out, sizeof out, "%s/.geometry_core_out_%d.str", dir, (int)getpid());
    force = (calls == 0 && env_double("SUPREM4_CORE_FORCE_FIRST", 0) != 0);
    {
	int every = (int)env_double("SUPREM4_CORE_EVERY", 0);
	if (every > 0 && calls % every == 0) force = 1;
    }
    if (requested) { force = 1; requested = 0; }
    calls++;
    double t0 = prof_now();
    if (ig2_write_core(in) < 0) {
	fprintf(stderr, "[geometry-core] cannot write %s\n", in);
	return 0;
    }
    if (env_double("SUPREM4_CORE_RELOAD_ONLY", 0) != 0) {
	if (!force) { unlink(in); return 0; }
	if (ig2_read(in, 0, 1.0) < 0) panic("geometry core: cannot reload");
	create_db(nn == 0);
	unlink(in);
	xv = imptosol[XVEL];
	yv = imptosol[YVEL];
	if (xv >= 0 && yv >= 0)
	    for (i = 0; i < nn; i++) {
		nd[i]->sol[MAXIMP - 5] = nd[i]->sol[xv];
		nd[i]->sol[MAXIMP - 6] = nd[i]->sol[yv];
	    }
	fprintf(stderr, "[geometry-core] call %d: reloaded unchanged (test)\n", calls);
	return 1;
    }
    msg[0] = 0;
    double t1 = prof_now();
    prof_core_write += t1 - t0;
    push_max_points_param();
    if (suprem_core_set_param) suprem_core_set_param("oxide_grid_um", 1e4 * oxide_grid);
    rc = suprem_core_oxidation_check(in, out, env_double("SUPREM4_CORE_EVENT_DELTA", env_double("SUPREM4_CORE_DELTA", 1e-3)),
				     env_double("SUPREM4_CORE_MIN_COUPLING", -0.5), force, msg, (int)sizeof msg);
    /* the input mesh stays on disk until the reloaded mesh passes SUPREM's embedding check: a
     * failing reload is rolled back to it (2026-12-02); core_keep_input disposes of it */
    double t2 = prof_now();
    prof_core_run += t2 - t1;
    if (rc <= 0) {
	core_keep_input(in, calls);
	if (rc < 0) fprintf(stderr, "[geometry-core] call %d: %s; continuing with the current mesh\n", calls, msg);
	return 0;
    }
    if (ig2_read(out, 0, 1.0) < 0) panic("geometry core: cannot reload the regenerated mesh");
    create_db(nn == 0);
    unlink(out);
    prof_core_read += prof_now() - t2;
    xv = imptosol[XVEL];
    yv = imptosol[YVEL];
    if (xv >= 0 && yv >= 0)
	for (i = 0; i < nn; i++) {
	    nd[i]->sol[MAXIMP - 5] = nd[i]->sol[xv];
	    nd[i]->sol[MAXIMP - 6] = nd[i]->sol[yv];
	}
    fprintf(stderr, "[geometry-core] call %d: mesh replaced: %s\n", calls, msg);
    {   /* SUPREM's own embedding check on the reloaded mesh */
	extern int mesh_trial_validate_embedding(double, int *);
	int bad = -1, j;
	if (!mesh_trial_validate_embedding(0.0, &bad)) {
	    fprintf(stderr, "[geometry-core] call %d: reloaded mesh FAILS SUPREM embedding check at triangle %d", calls, bad);
	    if (bad >= 0 && bad < ne)
		for (j = 0; j < 3; j++) fprintf(stderr, " (%.7f,%.7f)", 1e4 * xcord(pt_nd(vert_tri(bad, j))), 1e4 * ycord(pt_nd(vert_tri(bad, j))));
	    fprintf(stderr, "\n");
	    if (getenv("SUPREM4_CORE_KEEP_BAD")) ig2_write("core_embedding_fail.str", 0, 1.0);
	    /* (2026-12-02) never hand SUPREM an overlapping mesh: roll back to the input mesh */
	    if (ig2_read(in, 0, 1.0) < 0) panic("geometry core: cannot restore the mesh after a failed embedding check");
	    create_db(nn == 0);
	    if (xv >= 0 && yv >= 0)
		for (i = 0; i < nn; i++) {
		    nd[i]->sol[MAXIMP - 5] = nd[i]->sol[xv];
		    nd[i]->sol[MAXIMP - 6] = nd[i]->sol[yv];
		}
	    fprintf(stderr, "[geometry-core] call %d: rolled back to the mesh before the call\n", calls);
	    core_keep_input(in, calls);
	    return 0;
	}
    }
    core_keep_input(in, calls);
    return 1;
}

/* Continuous collision limit (core-owned geometry): for every exposed
 * boundary vertex p and exposed edge (a,b) not attached to p, the clearance
 * d0 = dist(p, ab) may shrink by at most half within the step under the
 * current point velocities.  Approaching surfaces therefore never touch: they
 * converge until the clearance is below delta, where the core's gap event
 * merges them; for pairs already closer than delta/2 a regeneration is
 * requested as well.  Returns the limited step.
 * (2026-12-02, audit C5) pairs closer than delta/2 were skipped entirely, so a closing pair
 * could cross within the current step before the core saw it; they are now limited by the
 * same half-clearance rule (and the core is still asked to merge them at the next call).
 * Internal interfaces are not checked here on purpose: the material between them is meshed,
 * and SUPREM's own trial-motion checks reject a step that inverts its triangles.  The search
 * uses a bucket grid of the exposed points and a sorted edge list for the corner test
 * (it was a triple loop over the exposed edges). */
static int coll_edge_cmp(const void *x, const void *y)
{
    const int *a = (const int *)x, *b = (const int *)y;
    return a[0] != b[0] ? (a[0] < b[0] ? -1 : 1) : a[1] != b[1] ? (a[1] < b[1] ? -1 : 1) : 0;
}
static int coll_joined(int (*sorted)[2], int n, int p, int q)
{
    int key[2];
    key[0] = p < q ? p : q; key[1] = p < q ? q : p;
    return bsearch(key, sorted, (size_t)n, sizeof(*sorted), coll_edge_cmp) != NULL;
}
double geometry_core_collision_dt(double dt)
{
    const char *e = getenv("SUPREM4_CORE_DELTA");
    double delta = 1e-4 * ((e && *e) ? atof(e) : 1e-3);   /* cm */
    int t, j, ne_x = 0, i, k, close = 0, np_x = 0, gx, gy, cx, cy;
    int (*edge)[2], (*sorted)[2], *pts, *head, *next, *mark;
    double lim = dt, vmax = 0, reach, gx0 = 1e300, gy0 = 1e300, gx1 = -1e300, gy1 = -1e300, cell;
    if (!geometry_core_enabled() || dt <= 0) return dt;
    edge = malloc(sizeof(*edge) * (size_t)(3 * ne + 1));
    sorted = malloc(sizeof(*sorted) * (size_t)(3 * ne + 1));
    pts = malloc(sizeof(int) * (size_t)(6 * ne + 1));
    mark = calloc((size_t)(np > 0 ? np : 1), sizeof(int));
    if (!edge || !sorted || !pts || !mark) { free(edge); free(sorted); free(pts); free(mark); return dt; }
    for (t = 0; t < ne; t++) {
	if (dead_tri(t)) continue;
	for (j = 0; j < 3; j++)
	    if (tri[t]->nb[j] == EXPOSED) {
		edge[ne_x][0] = pt_nd(vert_tri(t, (j + 1) % 3));
		edge[ne_x][1] = pt_nd(vert_tri(t, (j + 2) % 3));
		ne_x++;
	    }
    }
    for (i = 0; i < ne_x; i++) {
	sorted[i][0] = edge[i][0] < edge[i][1] ? edge[i][0] : edge[i][1];
	sorted[i][1] = edge[i][0] < edge[i][1] ? edge[i][1] : edge[i][0];
    }
    qsort(sorted, (size_t)ne_x, sizeof(*sorted), coll_edge_cmp);
    for (i = 0; i < ne_x; i++)
	for (k = 0; k < 2; k++) {
	    int p = edge[i][k];
	    double v = hypot(pt[p]->vel[0], pt[p]->vel[1]);
	    if (v > vmax) vmax = v;
	    if (p >= 0 && p < np && !mark[p]) {
		mark[p] = 1;
		pts[np_x++] = p;
		if (xcord(p) < gx0) gx0 = xcord(p);
		if (xcord(p) > gx1) gx1 = xcord(p);
		if (ycord(p) < gy0) gy0 = ycord(p);
		if (ycord(p) > gy1) gy1 = ycord(p);
	    }
	}
    reach = 2 * vmax * dt + 4 * delta;   /* pairs farther apart cannot matter */
    /* bucket grid over the exposed points: cells of at least reach (a query touches few
     * cells), at most 1024 x 1024 */
    cell = sqrt(((gx1 - gx0) * (gy1 - gy0) + 1e-300) / (np_x > 0 ? np_x : 1));
    if (cell < reach) cell = reach;
    if (cell <= 0) cell = 1e-8;
    gx = (int)((gx1 - gx0) / cell) + 1; gy = (int)((gy1 - gy0) / cell) + 1;
    if (gx > 1024) { gx = 1024; cell = fmax(cell, (gx1 - gx0) / 1023.0); }
    if (gy > 1024) { gy = 1024; cell = fmax(cell, (gy1 - gy0) / 1023.0); }
    gx = (int)((gx1 - gx0) / cell) + 1; gy = (int)((gy1 - gy0) / cell) + 1;
    head = malloc(sizeof(int) * (size_t)gx * (size_t)gy);
    next = malloc(sizeof(int) * (size_t)(np_x + 1));
    if (!head || !next) { free(edge); free(sorted); free(pts); free(mark); free(head); free(next); return dt; }
    for (i = 0; i < gx * gy; i++) head[i] = -1;
    for (i = 0; i < np_x; i++) {
	cx = (int)((xcord(pts[i]) - gx0) / cell); cy = (int)((ycord(pts[i]) - gy0) / cell);
	if (cx >= gx) cx = gx - 1;
	if (cy >= gy) cy = gy - 1;
	next[i] = head[cy * gx + cx];
	head[cy * gx + cx] = i;
    }
    for (i = 0; i < ne_x; i++) {
	int a = edge[i][0], b = edge[i][1], i0, i1, j0, j1, ci, cj, n;
	double ax = xcord(a), ay = ycord(a), bx = xcord(b), by = ycord(b);
	double ex = bx - ax, ey = by - ay, l2 = ex * ex + ey * ey;
	double x0 = fmin(ax, bx) - reach, x1 = fmax(ax, bx) + reach, y0 = fmin(ay, by) - reach, y1 = fmax(ay, by) + reach;
	if (l2 <= 0) continue;
	i0 = (int)floor((x0 - gx0) / cell); i1 = (int)floor((x1 - gx0) / cell);
	j0 = (int)floor((y0 - gy0) / cell); j1 = (int)floor((y1 - gy0) / cell);
	if (i0 < 0) i0 = 0;
	if (j0 < 0) j0 = 0;
	if (i1 > gx - 1) i1 = gx - 1;
	if (j1 > gy - 1) j1 = gy - 1;
	for (cj = j0; cj <= j1; cj++)
	    for (ci = i0; ci <= i1; ci++)
		for (n = head[cj * gx + ci]; n >= 0; n = next[n]) {
		    int p = pts[n];
		    double px, py, u, qx, qy, d0, nx, ny, vqx, vqy, closing, tp;
		    if (p == a || p == b) continue;
		    px = xcord(p); py = ycord(p);
		    if (px < x0 || px > x1 || py < y0 || py > y1) continue;
		    u = ((px - ax) * ex + (py - ay) * ey) / l2;
		    /* the nearest point is an endpoint joined to p by an edge: a corner, not an approach */
		    if (u <= 0 || u >= 1) {
			if (coll_joined(sorted, ne_x, p, (u <= 0) ? a : b)) continue;
			u = (u <= 0) ? 0 : 1;
		    }
		    qx = ax + u * ex; qy = ay + u * ey;
		    d0 = hypot(px - qx, py - qy);
		    if (d0 <= 0 || d0 > reach) continue;
		    if (d0 < 0.5 * delta) close++;
		    nx = (px - qx) / d0; ny = (py - qy) / d0;
		    vqx = (1 - u) * pt[a]->vel[0] + u * pt[b]->vel[0];
		    vqy = (1 - u) * pt[a]->vel[1] + u * pt[b]->vel[1];
		    closing = -((pt[p]->vel[0] - vqx) * nx + (pt[p]->vel[1] - vqy) * ny);
		    if (closing > 0) {
			tp = 0.5 * d0 / closing;
			if (tp < lim) lim = tp;
		    }
		    {
			struct moving_point mp = {xcord(p), ycord(p), pt[p]->vel[0], pt[p]->vel[1]};
			struct moving_point ma = {ax, ay, pt[a]->vel[0], pt[a]->vel[1]}, mb = {bx, by, pt[b]->vel[0], pt[b]->vel[1]};
			lim = half_clearance_time(&mp, &ma, &mb, d0, lim);
		    }
		}
    }
    free(edge); free(sorted); free(pts); free(mark); free(head); free(next);
    if (lim < 0.2 * dt || close) geometry_core_request();
    if (getenv("SUPREM4_CORE_SPEED_DIAG"))
	fprintf(stderr, "[core-collision] dt %.3e -> %.3e, %d pairs closer than delta/2\n", dt, lim, close);
    return lim;
}

/* M1.5: after an etch or a deposit.  The core repairs the events SUPREM's
 * grid code left (slivers, needles below delta) and makes the mesh
 * boundary-conforming Delaunay; the result is reloaded like "structure
 * infile=".  No velocities here (not inside an oxidation).  Returns 1 when
 * the mesh was replaced. */
int geometry_core_after_geometry(const char *what)
{
    static int calls = 0;
    char in[1024], out[1024], msg[4096];
    const char *dir;
    int rc;

    if (!geometry_core_on()) return 0;
    /* (2026-12-02, audit C2) deposit.c sets the film's metadata for this call; when the call is
     * skipped it must not reach a later, unrelated geometry call */
    if (mode != TWOD || env_double("SUPREM4_CORE_ETCH_DEPOSIT", 1) == 0 || !suprem_core_geometry_check || nn == 0 || ne == 0) {
	if (suprem_core_set_param) suprem_core_set_param("deposit_region", -1.0);
	return 0;
    }
    dir = getenv("SUPREM4_CORE_TMP");
    if (!dir || !*dir) dir = ".";
    snprintf(in, sizeof in, "%s/.geometry_core_gin_%d.str", dir, (int)getpid());
    snprintf(out, sizeof out, "%s/.geometry_core_gout_%d.str", dir, (int)getpid());
    calls++;
    if (ig2_write_core(in) < 0) {
	fprintf(stderr, "[geometry-core] %s %d: cannot write %s\n", what, calls, in);
	return 0;
    }
    msg[0] = 0;
    push_max_points_param();
    rc = suprem_core_geometry_check(in, out, env_double("SUPREM4_CORE_EVENT_DELTA", env_double("SUPREM4_CORE_DELTA", 1e-3)),
				    msg, (int)sizeof msg);
    unlink(in);
    if (rc < 0) {
	fprintf(stderr, "[geometry-core] %s %d: %s; continuing with SUPREM's mesh\n", what, calls, msg);
	return 0;
    }
    if (rc == 0) {
	fprintf(stderr, "[geometry-core] %s %d: ok\n", what, calls);
	return 0;
    }
    if (ig2_read(out, 0, 1.0) < 0) panic("geometry core: cannot reload the mesh after etch/deposit");
    create_db(nn == 0);
    unlink(out);
    fprintf(stderr, "[geometry-core] %s %d: mesh replaced: %s\n", what, calls, msg);
    return 1;
}

/* Deck command `regrid`: the geometry core regenerates the whole mesh from
 * its boundary representation with an isotropic size field taken from the
 * current mesh (a tensor-product `line` grid becomes graded near-equilateral
 * elements: fine columns no longer run through the whole depth), refined
 * where a dopant varies by more than `decades` per element and, with
 * coarsen > 1, coarsened in flat silicon by up to that factor.  Fields are
 * transferred with the core's inventory restoration; the result is reloaded
 * like "structure infile=". */
extern int suprem_core_regrid(const char *in_path, const char *out_path, double hmax, double scale, double decades,
			      double coarsen, double hgrad, double hmin, char *msg, int msglen) __attribute__((weak));
extern void suprem_core_regrid_set_material_aware(int on) __attribute__((weak));
#include "check.h"
static int regrid_now(double coarsen, const char *why);
/* the deck's regrid parameters (0.0 for hmax = domain-scaled default in the core) */
static double rg_hmax = 0.0, rg_scale = 1.0, rg_decades = 0.25, rg_hgrad = 1.3, rg_hmin = 0.0;
/* Automatic regrid (SUPREM4_AUTO_REGRID, default on with the core): after
 * initialize (the tensor-product line grid becomes graded) and after long
 * diffusions (>= 30 min). Refine-only: the diffusion regrid refines where a
 * dopant varies by more than 0.25 decades per element and never coarsens
 * (2026-12-10; it coarsened "flat" profiles by up to 2x, which took a 1D NPN
 * column to 184 points with 0.1-0.2 um elements across the junctions: the pinch
 * resistor read 23.9 kOhm/sq against 2.0 converged). Only the point budget
 * (max.points) coarsens. */
/* `method keep.grid` (2026-12-10): the deck's line grid is kept: none of the
 * automatic regrids runs (as SUPREM4_AUTO_REGRID=0).  A coarse tensor grid
 * (2 um columns of 20 nm rows: the NPN mask grid) stays a tensor grid through
 * the flow; the isotropic regrid would refine it to hmax 0.5 um.  The point
 * budget (max.points) and the deck's own `regrid` still apply. */
/* A method setting, as max.points: it holds for the rest of the run and geometry_core_reset()
 * (initialize, structure infile=) keeps it.  Decks give `method` before `initialize`
 * (rit_npn1991: line 88, initialize line 118), so clearing it there would drop it. */
static int deck_keep_grid = 0;
void geometry_core_set_keep_grid(int on) { deck_keep_grid = on != 0; }
void geometry_core_auto_regrid(const char *why, double coarsen)
{
    if (deck_keep_grid) return;
    if (mode != TWOD || !geometry_core_on() || !suprem_option("SUPREM4_AUTO_REGRID")) return;
    regrid_now(coarsen, why);
}
/* Material-aware regrid after thin-film barrier layering: replaces the legacy
 * sp_gredg() interface splits (which create high-aspect-ratio shark-tooth
 * slivers into bulk silicon) with structured right-angled barrier layers and
 * smoothly graded silicon triangles. */
void geometry_core_thin_film_regrid(void)
{
    if (deck_keep_grid) return;
    if (mode != TWOD || !geometry_core_on() || !suprem_option("SUPREM4_AUTO_REGRID")) return;
    if (suprem_core_regrid_set_material_aware) suprem_core_regrid_set_material_aware(1);
    (void)regrid_now(0.0, "auto regrid (thin film)");
    if (suprem_core_regrid_set_material_aware) suprem_core_regrid_set_material_aware(0);
}
void geometry_core_budget_regrid(const char *why)
{
    int max_pts;
    if (!geometry_core_on() || mode != TWOD || nn == 0 || ne == 0) return;
    max_pts = geometry_core_get_max_points();
    if (max_pts <= 0 || np <= (int)(1.10 * max_pts)) return;
    fprintf(stderr, "[point-budget] %s: %d points exceeds budget %d; running material-aware regrid\n",
	    why, np, max_pts);
    if (suprem_core_regrid_set_material_aware) suprem_core_regrid_set_material_aware(1);
    (void)regrid_now(2.0, why);
    if (suprem_core_regrid_set_material_aware) suprem_core_regrid_set_material_aware(0);
}
extern int suprem_core_device_mesh(const char *in_path, const char *out_path, double first_um, double depth_um,
				   double dpsi_v, char *msg, int msglen) __attribute__((weak));
/* `regrid device` (2026-12-12): the device mesh (suprem_core_device_mesh).  A device mesh that
 * cannot be built leaves SUPREM's mesh as it is: the structure saved next is the process mesh. */
static int device_regrid(double first, double depth, double dpsi)
{
    char in[1024], out[1024], msg[4096];
    const char *dir;
    int rc;
    if (!suprem_core_device_mesh || mode != TWOD || nn == 0 || ne == 0) {
	fprintf(stderr, "regrid device: needs the geometry core and a 2D structure; keeping SUPREM's mesh\n");
	return 0;
    }
    dir = getenv("SUPREM4_CORE_TMP");
    if (!dir || !*dir) dir = ".";
    snprintf(in, sizeof in, "%s/.device_in_%d.str", dir, (int)getpid());
    snprintf(out, sizeof out, "%s/.device_out_%d.str", dir, (int)getpid());
    if (ig2_write_core(in) < 0) {
	fprintf(stderr, "regrid device: cannot write %s; keeping SUPREM's mesh\n", in);
	return 0;
    }
    msg[0] = 0;
    rc = suprem_core_device_mesh(in, out, first, depth, dpsi, msg, (int)sizeof msg);
    unlink(in);
    if (rc <= 0) {
	fprintf(stderr, "regrid device: %s; keeping SUPREM's mesh\n", msg);
	return 0;
    }
    if (ig2_read(out, 0, 1.0) < 0) panic("regrid device: cannot reload the device mesh");
    create_db(nn == 0);
    unlink(out);
    fprintf(stderr, "regrid device: %s\n", msg);
    return 1;
}
int user_regrid(char *par, struct par_str *param)
{
    int rc;
    if (get_bool(param, "device"))
	return device_regrid(get_float(param, "surf.first"), get_float(param, "surf.depth"),
			     get_float(param, "dpsi")) < 0 ? -1 : 0;
    /* the deck's values (they were not passed before 2026-11-29: decades was always 0.25) */
    rg_hmax = is_specified(param, "hmax") ? get_float(param, "hmax") : 0.0;
    rg_scale = get_float(param, "scale");
    rg_decades = get_float(param, "decades"); rg_hgrad = get_float(param, "hgrad");
    rg_hmin = get_float(param, "hmin");
    if (suprem_core_regrid_set_material_aware) suprem_core_regrid_set_material_aware(1);
    rc = regrid_now(get_float(param, "coarsen"), "regrid");
    if (suprem_core_regrid_set_material_aware) suprem_core_regrid_set_material_aware(0);
    rg_hmax = 0.0; rg_scale = 1.0; rg_decades = 0.25; rg_hgrad = 1.3; rg_hmin = 0.0;
    return rc < 0 ? -1 : 0;
}
static int regrid_now(double coarsen, const char *why)
{
    static int calls = 0;
    char in[1024], out[1024], msg[4096];
    const char *dir;
    int rc;

    if (!suprem_core_regrid) {
	fprintf(stderr, "regrid: this build has no geometry core\n");
	return -1;
    }
    if (mode != TWOD || nn == 0 || ne == 0) {
	fprintf(stderr, "regrid: needs a 2D structure\n");
	return -1;
    }
    dir = getenv("SUPREM4_CORE_TMP");
    if (!dir || !*dir) dir = ".";
    snprintf(in, sizeof in, "%s/.regrid_in_%d.str", dir, (int)getpid());
    snprintf(out, sizeof out, "%s/.regrid_out_%d.str", dir, (int)getpid());
    calls++;
    if (ig2_write_core(in) < 0) {
	fprintf(stderr, "regrid %d: cannot write %s\n", calls, in);
	return -1;
    }
    msg[0] = 0;
    push_max_points_param();
    rc = suprem_core_regrid(in, out, rg_hmax, rg_scale, rg_decades, coarsen, rg_hgrad, rg_hmin, msg, (int)sizeof msg);
    unlink(in);
    if (rc <= 0) {
	fprintf(stderr, "%s %d: %s; keeping SUPREM's mesh\n", why, calls, msg);
	return 0;
    }
    if (ig2_read(out, 0, 1.0) < 0) panic("regrid: cannot reload the regenerated mesh");
    create_db(nn == 0);
    unlink(out);
    fprintf(stderr, "%s %d: %s\n", why, calls, msg);
    return 1;
}

/* Polygon etch through the geometry core (2026-11-28; SUPREM4_POLYGON_ETCH, default on
 * with the core): the material outlines minus the cutter polygon, remeshing only the
 * band the cutter touches (core/src/etch.cpp).  Returns 1 (mesh replaced), 0 (nothing
 * to etch) or -1 (not available or refused: the caller cuts the mesh itself). */
extern int suprem_core_etch(const char *in_path, const char *out_path, const double *xy, int n, int material,
			    char *msg, int msglen) __attribute__((weak));
int geometry_core_polygon_etch(float **p, int nump, int mater)
{
    static int calls = 0;
    char in[1024], out[1024], msg[4096];
    const char *dir;
    double *xy;
    int rc, i;
    if (!geometry_core_on() || !suprem_option("SUPREM4_POLYGON_ETCH")) return -1;
    if (!suprem_core_etch || mode != TWOD || nn == 0 || nump < 3) return -1;
    dir = getenv("SUPREM4_CORE_TMP");
    if (!dir || !*dir) dir = ".";
    snprintf(in, sizeof in, "%s/.polygon_etch_in_%d.str", dir, (int)getpid());
    snprintf(out, sizeof out, "%s/.polygon_etch_out_%d.str", dir, (int)getpid());
    calls++;
    if (ig2_write_core(in) < 0) return -1;
    xy = malloc(sizeof(double) * 2 * nump);
    if (!xy) { unlink(in); return -1; }
    for (i = 0; i < nump; i++) { xy[2 * i] = p[0][i] * 1e4; xy[2 * i + 1] = p[1][i] * 1e4; }
    msg[0] = 0;
    rc = suprem_core_etch(in, out, xy, nump, mater, msg, (int)sizeof msg);
    {   /* test data: keep the input and the cutter (SUPREM4_ETCH_DUMP=dir) */
	const char *dd = getenv("SUPREM4_ETCH_DUMP");
	if (dd && *dd) {
	    char name[1100]; FILE *f;
	    snprintf(name, sizeof name, "%s/etch_%03d.str", dd, calls);
	    if (rename(in, name) != 0) {   /* across file systems: copy */
		FILE *a = fopen(in, "rb"), *b = fopen(name, "wb"); char buf[65536]; size_t k;
		if (a && b) while ((k = fread(buf, 1, sizeof buf, a)) > 0) fwrite(buf, 1, k, b);
		if (a) fclose(a); if (b) fclose(b);
	    }
	    snprintf(name, sizeof name, "%s/etch_%03d.cutter", dd, calls);
	    if ((f = fopen(name, "w"))) { fprintf(f, "%d\n", mater); for (i = 0; i < nump; i++) fprintf(f, "%.17g %.17g\n", xy[2*i], xy[2*i+1]); fclose(f); }
	}
    }
    free(xy);
    unlink(in);
    if (rc < 0) {
	fprintf(stderr, "[geometry-core] polygon etch %d: %s; SUPREM cuts the mesh\n", calls, msg);
	return -1;
    }
    if (rc == 0) {
	fprintf(stderr, "[geometry-core] polygon etch %d: %s\n", calls, msg);
	return 0;
    }
    if (ig2_read(out, 0, 1.0) < 0) panic("polygon etch: cannot reload the etched mesh");
    create_db(nn == 0);
    unlink(out);
    fprintf(stderr, "[geometry-core] polygon etch %d: %s\n", calls, msg);
    return 1;
}

/* Isotropic (wet) etch through the geometry core (2026-11-29): the material within
 * thick of its exposed surface (core/src/etch.cpp, isotropic_etch).  Returns 1 (mesh
 * replaced), 0 (nothing to etch) or -1 (not available or refused). */
extern int suprem_core_isotropic_etch(const char *in_path, const char *out_path, int material, double thick_um,
				      char *msg, int msglen) __attribute__((weak));
int geometry_core_isotropic_etch(int mater, double thick_cm)
{
    static int calls = 0;
    char in[1024], out[1024], msg[4096];
    const char *dir;
    int rc;
    if (!geometry_core_on()) return -1;
    if (!suprem_core_isotropic_etch || mode != TWOD || nn == 0) return -1;
    dir = getenv("SUPREM4_CORE_TMP");
    if (!dir || !*dir) dir = ".";
    snprintf(in, sizeof in, "%s/.iso_etch_in_%d.str", dir, (int)getpid());
    snprintf(out, sizeof out, "%s/.iso_etch_out_%d.str", dir, (int)getpid());
    calls++;
    if (ig2_write_core(in) < 0) return -1;
    msg[0] = 0;
    rc = suprem_core_isotropic_etch(in, out, mater, thick_cm * 1e4, msg, (int)sizeof msg);
    unlink(in);
    if (rc < 0) {
	fprintf(stderr, "[geometry-core] isotropic etch %d: %s\n", calls, msg);
	return -1;
    }
    if (rc == 0) {
	fprintf(stderr, "[geometry-core] isotropic etch %d: %s\n", calls, msg);
	return 0;
    }
    if (ig2_read(out, 0, 1.0) < 0) panic("isotropic etch: cannot reload the etched mesh");
    create_db(nn == 0);
    unlink(out);
    fprintf(stderr, "[geometry-core] isotropic etch %d: %s\n", calls, msg);
    return 1;
}

/* Silicide formation (core capi.cpp, silicide.cpp): Ti -> TiSi2, Co -> CoSi -> CoSi2, Ni -> NiSi -> NiSi2.
 * Remaining unreacted metal (um) per metal: set by deposit, consumed by growth, 0 after etch <metal> all;
 * -1 = unset since startup (e.g. .str restart), the core then estimates it from the mesh.
 * Per silicide of Co and Ni (2026-12-30): what has reacted but is too thin to be in the mesh yet, and the
 * used-up fraction of the nucleation time.  They are not stored in a .str file. */
struct suprem_silicide_step {		/* same as in core/src/capi.cpp */
    int stage, metal;
    double t0_C, t1_C, time_s, f0;
    double metal_left_um;
    double si_um, top_um, grow_um;
    double incub;
    double first_si_um, first_top_um;
    double t60_C;
    int direct;
    double keep[4];
    double push_um;
    double f_end;
    int full;
};
extern int suprem_core_silicide_init_mat(const char *in_path, const char *out_path, int metal_mat, const double keep[4],
                                         double push_um, char *msg, int msglen) __attribute__((weak));
extern int suprem_core_silicide(const char *in_path, const char *out_path, double t0_C, double t1_C, double time_s,
                                double ti_left_um, double *ti_reacted_um, char *msg, int msglen) __attribute__((weak));
extern int suprem_core_silicide_react(const char *in_path, const char *out_path, struct suprem_silicide_step *s, char *msg, int msglen) __attribute__((weak));
extern int suprem_core_silicide_measure(const char *in_path, int stage, int metal, double out[4]) __attribute__((weak));

static double silicide_metal_left_um[MAXMAT];
static double silicide_si_um[MAXMAT], silicide_top_um[MAXMAT], silicide_grow_um[MAXMAT], silicide_incub[MAXMAT];
static int silicide_thin_nickel = 0;
static int silicide_budget_inited = 0;
static void silicide_budget_init(void)
{
    int i;
    if (silicide_budget_inited) return;
    for (i = 0; i < MAXMAT; i++) silicide_metal_left_um[i] = -1.0;
    silicide_budget_inited = 1;
}

/* a new or loaded structure: nothing is owed, and the metal is estimated from the mesh, as at a restart */
static void silicide_reset(void)
{
    silicide_budget_inited = 0;
    silicide_budget_init();
    memset(silicide_si_um, 0, sizeof silicide_si_um);
    memset(silicide_top_um, 0, sizeof silicide_top_um);
    memset(silicide_grow_um, 0, sizeof silicide_grow_um);
    memset(silicide_incub, 0, sizeof silicide_incub);
    silicide_thin_nickel = 0;
}

void geometry_core_silicide_metal(int metal_mat, double thick_um)
{
    silicide_budget_init();
    if (metal_mat >= 0 && metal_mat < MAXMAT)
        silicide_metal_left_um[metal_mat] = thick_um > 0 ? thick_um : 0.0;
}

/* a new precursor film of thick_um, of which seed_um is already in the 2 nm seed silicide */
void geometry_core_silicide_deposit(int metal_mat, double thick_um, double seed_um)
{
    int first = metal_mat == Co ? CoSi : metal_mat == NiMat ? NiSi : -1, last = metal_mat == Co ? CoSi2 : NiSi2;
    geometry_core_silicide_metal(metal_mat, thick_um - seed_um);
    if (first < 0) return;
    silicide_si_um[first] = silicide_top_um[first] = silicide_grow_um[first] = 0;
    silicide_si_um[last] = silicide_top_um[last] = silicide_grow_um[last] = silicide_incub[last] = 0;
    /* up to 4.8 nm of nickel on silicon forms NiSi2 directly, from 300-400 C (critical thickness and
     * temperatures: OSTI 1499543; NiSi2 found at 500 C from 3 nm Ni: Tamura 2013) */
    if (metal_mat == NiMat) silicide_thin_nickel = thick_um <= 0.0048;
}

static int silicide_paths(char *in, char *out, int n)
{
    const char *dir = getenv("SUPREM4_CORE_TMP");
    if (!dir || !*dir) dir = ".";
    snprintf(in, n, "%s/.silicide_in_%d.str", dir, (int)getpid());
    snprintf(out, n, "%s/.silicide_out_%d.str", dir, (int)getpid());
    return ig2_write_core(in);
}

static void silicide_load(const char *out)
{
    if (ig2_read(out, 0, 1.0) < 0) panic("silicide: cannot reload the mesh");
    create_db(nn == 0);
    unlink(out);
}

static void silicide_clean_up(void)
{
    /* the geometry pass every etch and deposit gets: the conversion bands' round ends
     * at a gate's top corners left a 4 A notch in the silicide surface (obtuse slivers,
     * negative couplings; the next diffusion step collapsed to 1e-16 s) */
    { extern int geometry_core_after_geometry(const char *); geometry_core_after_geometry("silicide"); }
}

/* mark Si/Poly regions that actually share a point with a Co or Ni silicide so cleanup
 * rescaling never perturbs oxide-isolated regions (e.g., an unsilicided poly gate). */
static void silicide_touching_regs(int *touch, int maxr)
{
    int e, k, n;
    unsigned char *pt_sil = calloc((size_t)(np > 0 ? np : 1), 1);
    memset(touch, 0, sizeof(int) * (size_t)maxr);
    if (!pt_sil) return;
    for (n = 0; n < nn; n++) {
        int m = mat_nd(n);
        if (m == CoSi || m == CoSi2 || m == NiSi || m == NiSi2) pt_sil[nd[n]->pt] = 1;
    }
    for (e = 0; e < ne; e++) {
        int r = tri[e]->regnum, mat = mat_reg(r);
        if (r < 0 || r >= maxr || (mat != Si && mat != Poly) || touch[r]) continue;
        for (k = 0; k < 3; k++) if (pt_sil[nd[tri[e]->nd[k]]->pt]) { touch[r] = 1; break; }
    }
    free(pt_sil);
}

/* sum of concentration x area over silicide-touching silicon/poly and the silicides of cobalt and nickel,
 * and over those silicides alone */
static void silicide_dose(int slot, const int *touch, double *all, double *sil)
{
    int e, k;
    *all = *sil = 0;
    for (e = 0; e < ne; e++) {
        int r = tri[e]->regnum, mat = mat_reg(r);
        int is_sil = mat == CoSi || mat == CoSi2 || mat == NiSi || mat == NiSi2;
        double x[3], y[3], c = 0, a;
        if (!is_sil && !((mat == Si || mat == Poly) && touch && touch[r])) continue;
        for (k = 0; k < 3; k++) {
            int n = tri[e]->nd[k];
            x[k] = pt[nd[n]->pt]->cord[0]; y[k] = pt[nd[n]->pt]->cord[1];
            c += sol_nd(n, slot) / 3;
        }
        a = 0.5 * fabs((x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]));
        *all += a * c;
        if (is_sil) *sil += a * c;
    }
}

/* cobalt and nickel: the geometry pass moves the surfaces of thin layers, which changed the dose by 1-3 %;
 * the difference is put back into the silicides, or over the touching stack where it is too large for a thin
 * silicide (2026-12-30) */
static void silicide_clean_up_conserving(void)
{
    static const int imp[8] = { As, P, Sb, B, Asa, Pa, Sba, Ba };
    double before[8], all, sil;
    int touch[MAXREG];
    int i, n;
    silicide_touching_regs(touch, MAXREG);
    for (i = 0; i < 8; i++) if (imptosol[imp[i]] >= 0) silicide_dose(imptosol[imp[i]], touch, &before[i], &sil);
    silicide_clean_up();
    silicide_touching_regs(touch, MAXREG);
    {
        unsigned char *nd_touch = calloc((size_t)(nn > 0 ? nn : 1), 1);
        int e, k;
        if (nd_touch) {
            for (e = 0; e < ne; e++) {
                int r = tri[e]->regnum;
                if (r >= 0 && r < MAXREG && touch[r])
                    for (k = 0; k < 3; k++) nd_touch[tri[e]->nd[k]] = 1;
            }
        }
        for (i = 0; i < 8; i++) {
            int slot = imptosol[imp[i]];
            double scale;
            int whole;
            if (slot < 0) continue;
            silicide_dose(slot, touch, &all, &sil);
            if (!(all > 0)) continue;
            scale = sil > 0 ? 1 + (before[i] - all) / sil : 0;
            whole = scale < 0.7 || scale > 1.5;
            if (whole) scale = before[i] / all;
            if (whole && (scale < 0.9 || scale > 1.1)) continue;
            for (n = 0; n < nn; n++) {
                int mat = mat_nd(n);
                if (mat == CoSi || mat == CoSi2 || mat == NiSi || mat == NiSi2 ||
                    (whole && (mat == Si || mat == Poly) && (!nd_touch || nd_touch[n])))
                    sol_nd(n, slot) *= scale;
            }
        }
        /* Clamp active <= total after rescaling */
        for (i = 0; i < 4; i++) {
            int st = imptosol[imp[i]], sa = imptosol[imp[i + 4]];
            if (st < 0 || sa < 0) continue;
            for (n = 0; n < nn; n++)
                if (sol_nd(n, sa) > sol_nd(n, st)) sol_nd(n, sa) = sol_nd(n, st);
        }
        free(nd_touch);
    }
}

/* The front keeps C(silicide) = C(silicon) / Seg and pushes the rest into the silicon, spread over about
 * 7 nm (SUPREM4_SILICIDE_PUSH_NM; 0 = no push-out).  Fitted to arsenic SIMS after NiSi formation at 400 and
 * 450 C, Hoummada 2006 as shown in SISPAD 2013 P14; returns the range in um. */
static double silicide_push_out(int silicide, double temp_C, double keep[4])
{
    static const int dopant[4] = { As, P, Sb, B };
    double kT = 8.617e-5 * (273.15 + temp_C);
    int i;
    for (i = 0; i < 4; i++) {
        double m = impur[dopant[i]].seg[SEG0][silicide][Si] * exp(-impur[dopant[i]].seg[SEGE][silicide][Si] / kT);
        keep[i] = m > 1 ? 1 / m : 1;
    }
    return 1e-3 * env_double("SUPREM4_SILICIDE_PUSH_NM", 7.0);
}

/* before a precursor metal deposit: the first 2 nm of silicide on exposed silicon and poly */
int geometry_core_silicide_init_mat(int metal_mat)
{
    char in[1024], out[1024], msg[4096];
    double keep[4], push;
    int rc;
    silicide_budget_init();
    if (!geometry_core_on() || mode != TWOD || nn == 0 || !suprem_core_silicide_init_mat) return -1;
    if (silicide_paths(in, out, (int)sizeof in) < 0) return -1;
    msg[0] = 0;
    push = silicide_push_out(metal_mat == Co ? CoSi : metal_mat == NiMat ? NiSi : TiSi2, 450, keep);
    rc = suprem_core_silicide_init_mat(in, out, metal_mat, keep, push, msg, (int)sizeof msg);
    unlink(in);
    fprintf(stderr, "[geometry-core] %s\n", msg);
    if (rc <= 0) return rc;
    silicide_load(out);
    if (metal_mat == Ti) silicide_clean_up();
    else silicide_clean_up_conserving();
    return 1;
}

/* Ti -> TiSi2 */
static int silicide_titanium(double t0_C, double t1_C, double time_s)
{
    char in[1024], out[1024], msg[4096];
    double used = 0;
    int rc;
    if (!geometry_core_on() || mode != TWOD || nn == 0 || !suprem_core_silicide) return -1;
    if (silicide_paths(in, out, (int)sizeof in) < 0) return -1;
    msg[0] = 0;
    rc = suprem_core_silicide(in, out, t0_C, t1_C, time_s, silicide_metal_left_um[Ti], &used, msg, (int)sizeof msg);
    unlink(in);
    fprintf(stderr, "[geometry-core] %s\n", msg);
    if (rc <= 0) return rc;
    if (silicide_metal_left_um[Ti] > 0) {
        silicide_metal_left_um[Ti] -= used;
        if (silicide_metal_left_um[Ti] < 0) silicide_metal_left_um[Ti] = 0;
    }
    silicide_load(out);
    silicide_clean_up();
    return 1;
}

static int has_material(int mat)
{
    int i;
    for (i = 0; i < nreg; i++) if (mat_reg(i) == mat) return 1;
    return 0;
}

static int has_amorphous_si(void)
{
    extern double amorph_thr;
    int idx = imptosol[DAM], i;
    double thr = amorph_thr > 0 ? amorph_thr : 1.15e22;
    if (idx < 0) return 0;
    for (i = 0; i < nn; i++)
        if (mat_nd(i) == Si && sol_nd(i, idx) >= thr) return 1;
    return 0;
}

/* One reaction of cobalt or nickel, from the fraction f0 of the anneal on.  Returns the fraction at which
 * the metal ran out (stage 1; 1 = it did not). */
static double silicide_react(int stage, int metal, double t0_C, double t1_C, double time_s, double f0)
{
    const int first = metal == Co ? CoSi : NiSi, last = metal == Co ? CoSi2 : NiSi2, to = stage == 1 ? first : last;
    struct suprem_silicide_step s;
    char in[1024], out[1024], msg[4096];
    double was[4], is[4], used;
    int rc;
    if (!geometry_core_on() || mode != TWOD || nn == 0 || !suprem_core_silicide_react || !suprem_core_silicide_measure) return 1;
    memset(&s, 0, sizeof s);
    s.stage = stage; s.metal = metal; s.t0_C = t0_C; s.t1_C = t1_C; s.time_s = time_s; s.f0 = f0;
    s.metal_left_um = silicide_metal_left_um[metal];
    s.si_um = silicide_si_um[to]; s.top_um = silicide_top_um[to]; s.grow_um = silicide_grow_um[to]; s.incub = silicide_incub[to];
    s.t60_C = -1;
    if (stage == 2) {
        s.first_si_um = silicide_si_um[first]; s.first_top_um = silicide_top_um[first];
        if (metal == NiMat) {
            const char *env = getenv("SUPREM4_NISI2_TNUC");
            if (env && *env) s.t60_C = atof(env);
            else if (silicide_thin_nickel || has_amorphous_si()) s.t60_C = 0;
            s.direct = silicide_thin_nickel;
        }
    }
    s.push_um = silicide_push_out(to, t0_C > t1_C ? t0_C : t1_C, s.keep);
    if (silicide_paths(in, out, (int)sizeof in) < 0) return 1;
    msg[0] = 0;
    if (suprem_core_silicide_measure(in, stage, metal, was) < 0) { unlink(in); return 1; }
    rc = suprem_core_silicide_react(in, out, &s, msg, (int)sizeof msg);
    unlink(in);
    fprintf(stderr, "[geometry-core] %s\n", msg);
    if (rc < 0) return 1;
    if (stage == 1) silicide_metal_left_um[metal] = s.metal_left_um;
    silicide_incub[to] = s.incub;
    if (rc > 0) {
        /* what is really in the mesh after its clean-up; the difference is made up in the next step */
        silicide_load(out);
        silicide_clean_up_conserving();
        if (silicide_paths(in, out, (int)sizeof in) == 0) {
            if (suprem_core_silicide_measure(in, stage, metal, is) == 0 && is[0] > 0 && was[0] > 0) {
                used = (was[3] - is[3]) / was[0];			/* silicon converted */
                s.si_um -= used;
                s.top_um -= (is[2] - was[2]) / was[0] - used;	/* the stack's growth less the silicon's part */
                s.grow_um -= is[1] / is[0] - was[1] / was[0];
            }
            unlink(in);
        }
    }
    silicide_si_um[to] = s.si_um; silicide_top_um[to] = s.top_um; silicide_grow_um[to] = s.grow_um;
    if (stage == 2 && s.full) silicide_si_um[first] = silicide_top_um[first] = silicide_grow_um[first] = 0;
    return s.f_end;
}

/* at an anneal (time in s, temperatures in C): grow TiSi2, CoSi, CoSi2, NiSi and NiSi2 */
void geometry_core_silicide(double t0_C, double t1_C, double time_s)
{
    static const int metals[2] = { Co, NiMat };
    int k;
    silicide_budget_init();
    if (has_material(Ti)) {
        /* run if deposit set a positive budget, or after .str restart (-1) when seed silicide exists */
        if (silicide_metal_left_um[Ti] > 0 || (silicide_metal_left_um[Ti] < 0 && has_material(TiSi2)))
            silicide_titanium(t0_C, t1_C, time_s);
    } else if (silicide_metal_left_um[Ti] > 0) silicide_metal_left_um[Ti] = 0.0;
    if (time_s <= 0 || (t0_C < 200 && t1_C < 200)) return;
    for (k = 0; k < 2; k++) {
        const int m = metals[k], first = m == Co ? CoSi : NiSi;
        double f = 0;
        if (!has_material(m)) silicide_metal_left_um[m] = 0.0;
        else if (silicide_metal_left_um[m] > 0 || (silicide_metal_left_um[m] < 0 && has_material(first)))
            f = silicide_react(1, m, t0_C, t1_C, time_s, 0.0);
        /* the disilicide forms once the metal is used up or stripped */
        if (silicide_metal_left_um[m] == 0 && f < 1 && has_material(first))
            silicide_react(2, m, t0_C, t1_C, time_s, f);
    }
}

/* Polygon deposit through the geometry core (2026-11-28; SUPREM4_POLYGON_DEPOSIT): the
 * conformal coat as a polygon (structure grown by the thickness minus the structure),
 * triangulated and stitched onto the unchanged mesh (core/src/etch.cpp).  Returns the
 * film's region (>= 0, mesh replaced) or -1 (SUPREM builds the film itself). */
extern int suprem_core_deposit(const char *in_path, const char *out_path, int material, double thick_um, double space_um,
			       int layers, char *msg, int msglen) __attribute__((weak));
int geometry_core_polygon_deposit(int mater, double thick_cm, double space_cm, int layers)
{
    static int calls = 0;
    char in[1024], out[1024], msg[4096];
    const char *dir;
    int rc;
    if (!geometry_core_on() || !suprem_option("SUPREM4_POLYGON_DEPOSIT")) return -1;
    if (!suprem_core_deposit || mode != TWOD || nn == 0) return -1;
    dir = getenv("SUPREM4_CORE_TMP");
    if (!dir || !*dir) dir = ".";
    snprintf(in, sizeof in, "%s/.polygon_dep_in_%d.str", dir, (int)getpid());
    snprintf(out, sizeof out, "%s/.polygon_dep_out_%d.str", dir, (int)getpid());
    calls++;
    if (ig2_write_core(in) < 0) return -1;
    msg[0] = 0;
    rc = suprem_core_deposit(in, out, mater, thick_cm * 1e4, space_cm * 1e4, layers, msg, (int)sizeof msg);
    {   /* SUPREM4_DEPOSIT_DUMP=dir: keep the input and arguments for core_deposit replay */
	const char *dd = suprem_option("SUPREM4_DEPOSIT_DUMP");
	if (dd) {
	    char keep[1200], cmd[2600];
	    FILE *f;
	    snprintf(keep, sizeof keep, "%s/deposit_%03d_%d.str", dd, calls, (int)getpid());
	    snprintf(cmd, sizeof cmd, "cp '%s' '%s'", in, keep);
	    if (system(cmd) == 0) {
		snprintf(keep, sizeof keep, "%s/deposit_%03d_%d.args", dd, calls, (int)getpid());
		if ((f = fopen(keep, "w"))) { fprintf(f, "%d %.9g %.9g %d rc=%d\n", mater, thick_cm * 1e4, space_cm * 1e4, layers, rc); fclose(f); }
	    }
	}
    }
    unlink(in);
    if (rc < 0) {
	fprintf(stderr, "[geometry-core] polygon deposit %d: %s; SUPREM builds the film\n", calls, msg);
	return -1;
    }
    if (ig2_read(out, 0, 1.0) < 0) panic("polygon deposit: cannot reload the mesh");
    create_db(nn == 0);
    unlink(out);
    /* after a safety-net geometry pass the film's region number can change: the
     * film is then the highest-numbered region of the deposited material */
    if (rc >= nreg || mat_reg(rc) != mater) {
	int r2;
	rc = -1;
	for (r2 = 0; r2 < nreg; r2++) if (mat_reg(r2) == mater) rc = r2;
	if (rc < 0) panic("polygon deposit: no region of the deposited material after reload");
    }
    fprintf(stderr, "[geometry-core] polygon deposit %d: %s\n", calls, msg);
    return rc;
}
