static char sccsid[]="$Header: ig2_meshio.c rev 5.1 7/3/91 08:30:45";
/*----------------------------------------------------------------------
 *
 * ig2_io -   Reads/writes iggi-II files.
 *
 * Copyright c 1985 The board of trustees of the Leland Stanford
 *                  Junior University. All rights reserved.
 * This subroutine may not be used outside of the SUPREM4 computer
 * program without the prior written consent of Stanford University.
 *
 * Original: CSR Nov85 (tri program)
 * Modified: CSR Mar85 (do triangle codes on the way out)
 * Hacked  : CSR May85 (version for use in Suprem 4 - prior to making
 *			all this stuff rational)
 * Modified: MEL Apr86 (added the node save for the structure card)
 *                     (decided to postpone rationality a little longer)
 *---------------------------------------------------------------------*/
#include "global.h"
#include "constant.h"
#include "dbaccess.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "material.h"
#include "impurity.h"
#include "sysdep.h"
#include "expr.h"	/*for last_temp*/
#include "process_surface.h"

#define nop(J,I) nd[ tri[I]->nd[J] ]->pt
#define ngh(J,I) tri[I]->nb[J]

/* The mesh hand-over to and from the geometry core, within one process: the records of the structure file as binary
 * numbers (core/src/str_file.cpp, read_exchange and write_exchange; both sides must agree).  The text gave every double
 * back exactly, so the values are the same; writing and reading it took 14 % of a flow (2026-12-28). */
static const char core_magic[8] = { 'S', '4', 'M', 'E', 'S', 'H', '1', 0 };
enum { X_DIM, X_NVRT, X_NEDG, X_POINTS, X_REGIONS, X_TRIANGLES, X_SPECIES, X_NODES, X_ORIENTATION, X_VERSION, X_TRAILER, X_COUNT };

static int read_core_mesh(FILE *lu, const char *name, int flip, const double *scal)
{
    int h[X_COUNT], i, j, k, bad = 0, *t = NULL;
    double *d = NULL, temp;
    char *text = NULL, *line, *end;
#define GET(to, size, n) if ((n) > 0 && fread(to, size, (size_t)(n), lu) != (size_t)(n)) { bad = 1; goto done; }
    GET(h, sizeof(int), X_COUNT);
    GET(&temp, sizeof(double), 1);
    for (i = 0; i < X_COUNT; i++) if (h[i] < 0) bad = 1;
    if (bad || h[X_DIM] != 2 || h[X_NVRT] != 3 || h[X_NEDG] != 3 || h[X_SPECIES] > MAXIMP) { bad = 1; goto done; }
    dis_all();
    process_surface_clear();
    nvrt = h[X_NVRT]; nedg = h[X_NEDG];
    set_dim(h[X_DIM]);
    i = 2 * h[X_POINTS]; if ((k = h[X_SPECIES]) < 1) k = 1;
    d = salloc(double, i > k ? i : k);
    i = 9 * h[X_TRIANGLES];
    j = 2 * h[X_NODES]; if (j > i) i = j;
    if (h[X_REGIONS] > i) i = h[X_REGIONS];
    if (h[X_SPECIES] > i) i = h[X_SPECIES];
    t = salloc(int, i + 1);
    text = salloc(char, (h[X_VERSION] > h[X_TRAILER] ? h[X_VERSION] : h[X_TRAILER]) + 1);
    GET(text, 1, h[X_VERSION]);
    GET(d, sizeof(double), 2 * h[X_POINTS]);
    for (i = 0; i < h[X_POINTS]; i++) {
	float cord[MAXDIM];
	cord[0] = d[2 * i] * scal[0]; cord[1] = d[2 * i + 1] * scal[1];
	(void)mk_pt(2, cord);
    }
    GET(t, sizeof(int), h[X_REGIONS]);
    for (i = 0; i < h[X_REGIONS]; i++) (void)mk_reg(t[i]);
    GET(t, sizeof(int), 9 * h[X_TRIANGLES]);
    for (i = 0; i < h[X_TRIANGLES]; i++) {
	const int *r = t + 9 * i;
	int vert[MAXVRT], bc[MAXSID], vertf[MAXVRT], bcf[MAXSID];
	for (j = 0; j < 3; j++) { vert[j] = r[1 + j] - 1; bc[j] = r[4 + j] > 0 ? r[4 + j] - 1 : r[4 + j]; }
	if (flip) {
	    for (j = 0; j < 3; j++) {
		int b = bc[2 - j];
		vertf[j] = vert[2 - j];
		bcf[j] = b == -1022 ? -1023 : b == -1023 ? -1022 : b;
	    }
	    k = mk_ele(3, vertf, 3, bcf, r[0] - 1, TRUE);
	} else {
	    k = mk_ele(3, vert, 3, bc, r[0] - 1, TRUE);
	}
	set_father(k, r[7]); set_offspr(k, r[8]);
    }
    sub_ornt = h[X_ORIENTATION];
    last_temp = temp;
    if (last_temp == 0.0) last_temp = 1173.0;
    n_imp = h[X_SPECIES];
    GET(t, sizeof(int), n_imp);
    for (i = 0; i < n_imp; i++) {
	if (t[i] < 0 || t[i] >= MAXIMP) { bad = 1; goto done; }
	soltoimp[i] = t[i]; imptosol[soltoimp[i]] = i;
    }
    GET(t, sizeof(int), 2 * h[X_NODES]);
    for (i = 0; i < h[X_NODES]; i++) {
	k = mk_nd(t[2 * i], t[2 * i + 1]);
	GET(d, sizeof(double), n_imp);
	for (j = 0; j < num_sol(k); j++) set_sol_nd(k, j, d[j]);
    }
    GET(t, sizeof(int), n_imp);
    for (i = 0; i < n_imp; i++) {
	if (t[i]) SET_FLAGS(soltoimp[i], IMPLANTED_IMP);
	else CLEAR_FLAGS(soltoimp[i], IMPLANTED_IMP);
    }
    GET(text, 1, h[X_TRAILER]);
    text[h[X_TRAILER]] = 0;
    for (line = text; *line; line = end) {
	if ((end = strchr(line, '\n'))) *end++ = 0; else end = line + strlen(line);
	if (*line == 'G' && !process_surface_read(line, scal[0], scal[1])) bad = 1;
    }
#undef GET
    if (np == 0 || ne == 0 || num_reg == 0) bad = 1;
 done:
    if (d) free(d);
    if (t) free(t);
    if (text) free(text);
    if (bad) { fprintf(stderr, "ig2_read: the mesh hand-over %s is not usable\n", name); return -1; }
    check_active();
    return 0;
}

/*-----------------IG2_READ---------------------------------------------
 * Do the read.
 * Bugs: completely loses it on synchronization errors. Should do this
 *       in a line-oriented instead of token-oriented fashion. Some day.
 * Warnings: user input point / triangle / node numbers must be consecutive.
 *----------------------------------------------------------------------*/
ig2_read (name, flip, scale)
    char *name;		/* where the data is hiding */
    int flip;		/* flip y coords? */
    float scale;	/* scale factor */
{

    char iline[BUFSIZ];
    char flag[2], *alloc_nd(), *ip;
    int i, ierr, line, n, a, r, p, t;
    float cord[MAXDIM];
    int vert[MAXVRT], bc[MAXSID];
    int vertf[MAXVRT], bcf[MAXSID], b;
    FILE *lu;
    double x, scal[3];

    extern check_active();

    scal[0] = 1e-4*scale,
    scal[1] = 1e-4*((flip)? -scale : scale),
    scal[2] = 1e-4*scale;

    /* See if the file really exists */
    if ((lu = fopen(name, "rb")) == NULL) {
	fprintf(stderr, "ig2_read: cannot open %s\n", name);
	return (-1);
    }

    {
	char magic[sizeof core_magic];
	if (fread(magic, 1, sizeof magic, lu) == sizeof magic && !memcmp(magic, core_magic, sizeof magic)) {
	    ierr = read_core_mesh(lu, name, flip, scal);
	    fclose(lu);
	    return ierr;
	}
	rewind(lu);
    }

    /* Junk the previous mesh */
    dis_all();
    process_surface_clear();

    /*default to reading in a two dimensional mesh*/
    set_dim( 2 );

#define SKIP(I) while(isspace(*I)) I++; while(!isspace(*I)) I++;

    /* Read */
    line = ierr = 0;
    while (fgets( iline, BUFSIZ, lu) != NULL) {
	line++;
	sscanf( iline, "%1s", flag);

	switch(flag[0]) {

        case 'G':
            if(!process_surface_read(iline,scal[0],scal[1]))
                ugh(line,"invalid process surface construction record",ierr++);
            break;

	case 'D' :
	    /*read the dimensionality*/
	    if ((sscanf(iline, "D %d %d %d", &mode, &nvrt, &nedg)) != 3)
		{ ugh (line,"incomplete dimensional terms",ierr++); }
	    set_dim( mode );
	    break;

	case 'c' :
	    /*read the line data*/
	    if ( sscanf(iline,"c %d", &i ) != 1 )
		ugh( line, "incomplete point line", ierr++ );

	    /*read the solution values*/
	    ip = iline + 1;
	    SKIP( ip );

	    for(i = 0; i < mode; i++) {
		if ( sscanf( ip, "%le", &x ) != 1 ) {
		    ugh( line, "incomplete point line", ierr++ );
		    break;
		}
		/* Convert units before rounding to stored float precision. */
		cord[i] = x * scal[i];

		/*advance past the characters*/
		SKIP(ip);
	    }

	    (void)mk_pt(mode, cord);
	    break;

	case 'e':
	    /* We don't use edge data but we have to get past it. */
	    if ((sscanf(iline,"e %d", &i)) != 1)  {
		ugh( line, "incomplete edge line", ierr++ );
		break;
	    }
	    ip = iline + 1;
	    SKIP(ip);

	    for(i = 0; i < mode; i++) {
		if ( sscanf( ip, "%d", &a ) != 1 ) {
		    ugh( line, "incomplete edge line", ierr++ );
		    break;
		}

		/*advance past the characters*/
		SKIP(ip);
	    }
	    if ( sscanf( ip, "%d", &a ) != 1 ) {
		ugh( line, "incomplete edge line", ierr++ );
		break;
	    }


	    break;

	case 'r' :
	    /* Note the infamous down by -1 kludge */
	    if ((sscanf(iline,"r %d %d", &i, &n)) != 2)
		ugh(line, "need 2 items", ierr++);
	    else {
		(void)mk_reg(n);
		if (num_reg != i) ugh(line, "region sync error", ierr++);
	    }
	    break;

	case 'b' :
	    if (num_reg == 0)
		ugh(line,"no region yet",ierr++);
	    else
		if ((sscanf(iline,"b %d", &i)) != 1)
		    ugh (line, "need 1 item", ierr++);

		/* This code is borrowed from iggi2, which uses edges.
		   Suprem-IV doesn't (yet...)
		else
		    if (err = ad_edge(num_reg,i,reg[num_reg]->bnd,MAYBE,BEFORE))
			    ugh (line, err, ierr++);
		*/
	    break;

	case 't' :
	    /*read the element data*/
	    if ( sscanf(iline,"t %d %d", &n, &r ) != 2 )
		ugh( line, "incomplete node line", ierr++ );
	    r--;

	    /*skip over what's been read*/
	    ip = iline + 1;
	    SKIP(ip); SKIP(ip);

	    /*read the node numbers*/
	    for(i = 0; i < nvrt; i++) {
		if ( sscanf( ip, "%d", &(vert[i]) ) != 1 ) {
		    ugh( line, "incomplete node line", ierr++ );
		    break;
		}
		vert[i]--;

		/*skip a bit*/
		SKIP(ip);
	    }

	    /*read the edge codes*/
	    for(i = 0; i < nedg; i++) {
		if ( sscanf( ip, "%d", &(bc[i]) ) != 1 ) {
		    ugh( line, "incomplete node line", ierr++ );
		    break;
		}
		if (bc[i] > 0 ) bc[i]--;

		/*skip a bit*/
		SKIP(ip);
	    }

            if(flip)
            {
              for(i = 0; i < nvrt; i++)
                vertf[i] = vert[nvrt-1-i];
              for(i = 0; i < nedg; i++)
              {
                b = bc[nedg-1-i];
                if(b == -1022)
                  bcf[i] = -1023;
                else if(b == -1023)
                  bcf[i] = -1022;
                else
                  bcf[i] = b;
              }
            }

	    /*final true is for point creation, rather than node*/
            if(flip)
	      t = mk_ele(nvrt, vertf, nedg, bcf, r, TRUE);
            else
              t = mk_ele(nvrt, vert, nedg, bc, r, TRUE);

            /*optional data on sons and fathers*/
	    if ( sscanf(ip,"%d %d", &n, &r ) == 2 ) {
		set_father(t, n);
		set_offspr(t, r);
	    }

	    break;

	case 's' :
	    /*read in the number of solutions and their impurity numbers*/
	    if ( sscanf(iline,"s %d", &n_imp) != 1 )
		ugh( line, "no impurities on the s line", ierr++ );

	    /*loop to read in all the solution numbers*/
	    /*position ip after s %d*/
	    ip = iline+1;
	    SKIP(ip);

	    /* enter loop sitting on first character after digit */
	    for(i = 0; i < n_imp; i++) {

		/* better be a number */
		if ( sscanf(ip," %d", &(soltoimp[i])) != 1) {
		    ugh(line,"less data than specified impurity number",ierr++);
		    break;
		}
		imptosol[ soltoimp[i] ] = i;

		/* move up ip - depends on \n at end of line */
		SKIP(ip);
	    }
	    break;

	case 'I' :
	    if ( sscanf(iline,"I %d", &n_imp) != 1 )
		ugh( line, "no impurities on the I line", ierr++ );

	    /*loop to read in all the solution numbers*/
	    /*position ip after s %d*/
	    ip = iline+1;
	    SKIP(ip);

	    /* enter loop sitting on first character after digit */
	    for(i = 0; i < n_imp; i++) {

		/* better be a number */
		if ( sscanf(ip," %d", &n) != 1) {
		    ugh(line,"less data than specified impurity number",ierr++);
		    break;
		}
		if (n) SET_FLAGS(soltoimp[i], IMPLANTED_IMP);
		else CLEAR_FLAGS(soltoimp[i], IMPLANTED_IMP);

		/* move up ip - depends on \n at end of line */
		SKIP(ip);
	    }
	    break;

	case 'n' :
	    /*read the line data*/
	    if ( sscanf(iline,"n %d %d", &i, &n ) != 2 )
		ugh( line, "incomplete node line", ierr++ );

	    p = mk_nd(i, n);

	    /*read the solution values*/
	    ip = iline + 1;
	    SKIP(ip);
	    SKIP(ip);

	    for(i = 0; i < num_sol(p); i++) {
		if ( sscanf( ip, "%le", &x ) != 1 ) {
		    ugh( line, "incomplete node line", ierr++ );
		    break;
		}
		set_sol_nd(p, i, x);
		SKIP(ip);
	    }
	    break;

	case 'M':
	    if ( sscanf( iline, "M %d %le", &sub_ornt, &last_temp) < 1 )
		 ugh( line, "no orientation given", ierr++);
	    if (last_temp == 0.0) last_temp = 1173.0;
	    break;

	default :
	    /* ignore this line */
	    break;
	}
    } /* Next line */

    fclose(lu);

    if (np == 0 || ne==0 || num_reg==0)
	ugh(line, "mesh is not complete!", ierr++);

    check_active();

    return(-ierr);
}

ugh(line,s,ierr)
    char *s;
    int line,ierr;
{
    fprintf (stderr,"Input mesh error in line %d: %s \0",line,s);
}


/*-----------------IG2_WRITE--------------------------------------------
 * Write an IGGI-II format mesh.
 *----------------------------------------------------------------------*/
int ig2_write (name, lflip, scale)
    char *name;
    int lflip;
    float scale;
{
    FILE *lu;
    double scal[3];
    int ip, ir, it, is, in, i, bc;

    scal[0] = 1e+4*scale;
    scal[1] = 1e+4*((lflip)? -scale : scale);
    scal[2] = 1e+4*scale;


    /* If the file is stuck it ain't worth a <beep> */
    if ((lu = fopen(name, "w")) == NULL) {
	fprintf(stderr, "ig2_write: cannot open %s\n", name);
	return(-1);
    }

    /* The 0th step is to print what version of the program is being abused */
    fprintf( lu, "v %s\n", VERSION);

    /* write out the dimensionality*/
    fprintf( lu, "D %d %d %d\n", mode, nvrt, nedg );

    /* The next is to print the points one by one */
    for (ip = 0; ip < np; ip++) {
	fprintf (lu, "c %d", ip+1);
	/* Six-digit output collapsed narrow triangles and could invert them
	 * on restart. Preserve the scaled coordinate and solution precision. */
	for(i = 0; i < mode; i++) fprintf(lu, " %.17g", cordinate(ip,i)*scal[i]);
	fprintf (lu, "  0\n" );
    }

    /* Then the regions */
    for (ir = 0; ir < num_reg; ir++) {
	fprintf (lu, "r %d   %d\n", ir+1, mat_reg(ir));
    }

    /* Then the triangles */

    /*This brutal hack accounts for the down by one problem*/
#  define tcode(ie,j) ((neigh_t(ie,j) >= 0)? neigh_t(ie,j)+1 : neigh_t(ie,j))

    for(it = 0; it < ne; it++) {
        if (getenv("SUPREM4_DIAG_LIVE_TRIANGLES") && dead_tri(it)) continue;
	fprintf (lu, "t %d %d ", it+1, reg_tri(it) + 1);

        if(lflip)
        {
          for(i=num_vert(it)-1; i>=0; i--)
	    fprintf(lu,"%d ",pt_nd(vert_tri(it,i))+1);
          for(i=num_face(it)-1; i>=0; i--)
          {
            /* exchange bot/top boundary code */
            bc = tcode(it, i);
            if(bc == -1022)
              fprintf (lu, "%d ",  -1023 );
            else if( bc == -1023)
              fprintf (lu, "%d ",  -1022 );
            else
              fprintf (lu, "%d ",  bc );
          }
        }else
        {
          for(i=0; i < num_vert(it); i++)
            fprintf(lu,"%d ",pt_nd(vert_tri(it,i))+1);
          for(i=0; i < num_face(it); i++)
            fprintf (lu, "%d ", tcode(it, i) );
        }
	fprintf(lu, "%d %d ", father(it), offspr(it));
	fprintf( lu, "\n" );
    }

    /* print any model information that needs to be stored
       (this could be a monster if we all pull together as a team) */
    fprintf( lu, "M %d %e\n", sub_ornt, last_temp);

    /* print the node info line */
    fprintf( lu, "s %d  ", n_imp );
    for( is = 0; is < n_imp; is++ ) fprintf(lu, " %d", soltoimp[is]);
    fprintf( lu, "\n" );

    /* print the node data for all the nodes */
    for( in = 0; in < nn; in++ ) {
        if (getenv("SUPREM4_DIAG_LIVE_TRIANGLES") && dead_nd(in)) continue;
	fprintf( lu, "n %d   %d  ", pt_nd(in), mat_nd(in) );
	for( is = 0; is < num_sol(in); is++ ) fprintf(lu," %.17g", sol_nd(in,is));
	fprintf( lu, "\n" );
    }

    fprintf( lu, "I %d  ", n_imp );
    for( i = 0; i < n_imp; i++ ) fprintf(lu, " %d", IS_IMPLANTED(soltoimp[i]));
    fprintf( lu, "\n" );

    process_surface_write(lu,scal[0],scal[1]);
    /* a full disk shows only here: the file would be cut short */
    i = ferror(lu);
    if (fclose(lu) || i) {
	fprintf(stderr, "ig2_write: could not write all of %s (disk full?)\n", name);
	return(-1);
    }
    return(0);
}

static int core_env_on(const char *name)
{
    const char *e = getenv(name);
    return e && *e && strcmp(e, "0");
}

/* The present mesh for the geometry core: ig2_write(name, 0, 1.0) as binary numbers.  Text where a person or a tool is
 * going to read the file (SUPREM4_CORE_DUMP_EVERY / SUPREM4_DEPOSIT_DUMP keep the inputs) or with SUPREM4_CORE_TEXT set. */
int ig2_write_core(char *name)
{
    static int text_wanted = -1;
    FILE *lu;
    int h[X_COUNT], i, j, *t;
    double *d, temp;
    char buf[64], *trailer = NULL;
    size_t length = 0;
    FILE *mem;
    int ok = 1;
    if (text_wanted < 0)
	text_wanted = core_env_on("SUPREM4_CORE_TEXT") || core_env_on("SUPREM4_CORE_DUMP_EVERY") ||
		      core_env_on("SUPREM4_DEPOSIT_DUMP") || core_env_on("SUPREM4_DIAG_LIVE_TRIANGLES");
    if (text_wanted || mode != TWOD || nvrt != 3 || nedg != 3) return ig2_write(name, 0, 1.0);
    if (!(mem = open_memstream(&trailer, &length))) return ig2_write(name, 0, 1.0);
    process_surface_write(mem, 1e+4, 1e+4);
    fclose(mem);
    if ((lu = fopen(name, "wb")) == NULL) {
	fprintf(stderr, "ig2_write: cannot open %s\n", name);
	free(trailer);
	return(-1);
    }
#define PUT(from, size, n) if ((n) > 0 && fwrite(from, size, (size_t)(n), lu) != (size_t)(n)) ok = 0;
    h[X_DIM] = mode; h[X_NVRT] = nvrt; h[X_NEDG] = nedg;
    h[X_POINTS] = np; h[X_REGIONS] = num_reg; h[X_TRIANGLES] = ne; h[X_SPECIES] = n_imp; h[X_NODES] = nn;
    h[X_ORIENTATION] = sub_ornt; h[X_VERSION] = strlen(VERSION); h[X_TRAILER] = length;
    sprintf(buf, "%e", last_temp); temp = atof(buf);		/* the digits a structure file keeps */
    PUT(core_magic, 1, sizeof core_magic);
    PUT(h, sizeof(int), X_COUNT);
    PUT(&temp, sizeof(double), 1);
    PUT(VERSION, 1, h[X_VERSION]);
    d = salloc(double, 2 * np + n_imp + 1);
    t = salloc(int, 9 * ne + 2 * nn + num_reg + n_imp + 1);
    for (i = 0; i < np; i++) for (j = 0; j < 2; j++) d[2 * i + j] = cordinate(i,j) * 1e+4;
    PUT(d, sizeof(double), 2 * np);
    for (i = 0; i < num_reg; i++) t[i] = mat_reg(i);
    PUT(t, sizeof(int), num_reg);
    for (i = 0; i < ne; i++) {
	int *r = t + 9 * i;
	r[0] = reg_tri(i) + 1;
	for (j = 0; j < 3; j++) { r[1 + j] = pt_nd(vert_tri(i,j)) + 1; r[4 + j] = tcode(i, j); }
	r[7] = father(i); r[8] = offspr(i);
    }
    PUT(t, sizeof(int), 9 * ne);
    for (i = 0; i < n_imp; i++) t[i] = soltoimp[i];
    PUT(t, sizeof(int), n_imp);
    for (i = 0; i < nn; i++) { t[2 * i] = pt_nd(i); t[2 * i + 1] = mat_nd(i); }
    PUT(t, sizeof(int), 2 * nn);
    for (i = 0; i < nn; i++) {
	for (j = 0; j < n_imp; j++) d[j] = sol_nd(i,j);
	PUT(d, sizeof(double), n_imp);
    }
    for (i = 0; i < n_imp; i++) t[i] = IS_IMPLANTED(soltoimp[i]);
    PUT(t, sizeof(int), n_imp);
    PUT(trailer, 1, length);
#undef PUT
    free(d); free(t); free(trailer);
    if (fclose(lu) || !ok) {
	fprintf(stderr, "ig2_write: could not write all of %s (disk full?)\n", name);
	return(-1);
    }
    return(0);
}
