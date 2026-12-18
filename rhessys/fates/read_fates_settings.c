/*--------------------------------------------------------------*/
/*								*/
/*	read_fates_settings					*/
/*								*/
/*	Reads the FATES settings file given with			*/
/*	-demog_settings <file> into the command_line fields the	*/
/*	FATES host applies in veg_host_init.			*/
/*								*/
/*	One keyword per line, '#' starts a comment, blank lines	*/
/*	are ignored. Every keyword is optional (missing = stock	*/
/*	FATES / off); each may appear once, except mort_disturb.	*/
/*	Unknown keywords and bad values stop the run.		*/
/*								*/
/*	regeneration_model  default | trs			*/
/*	daylength_factor    on | off				*/
/*	disperse_cell       <m per flow-table unit>		*/
/*	min_n               <stems/ha>				*/
/*	l2fr_max            <ratio>				*/
/*	browse              <rate 1/yr> <height m> <pft,pft,...>	*/
/*	suppress            <g_crit cm/yr> <dbh_max cm>		*/
/*	                    <min canopy layer> <pft:rate> ...	*/
/*	mort_disturb        <frac 0-1> <patch ID,patch ID,...>	*/
/*	daylight_substeps   <n, 1-12>				*/
/*	leaf_energy_balance on | off				*/
/*	ground_radiation    legacy | fates			*/
/*	canopy_radiation_water legacy | fates (needs		*/
/*	                    ground_radiation fates)		*/
/*	evergreen_seasonal  <drop fraction 0-1> <drop day>	*/
/*	                    <drop days> <flush day> <flush days>	*/
/*								*/
/*	PFTs are named as in fates_pftname of the FATES		*/
/*	parameter file; an unknown name stops the run.		*/
/*	Settings are not stored in restart files: give the same	*/
/*	file again when restarting.				*/
/*								*/
/*--------------------------------------------------------------*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "rhessys.h"

#define FS_MAXPFT 30
#define FS_NAMELEN 64

static char fs_file[FILEPATH_LEN];
static int fs_line;

static void fs_fatal(const char *msg, const char *what)
{
	fprintf(stderr, "FATAL ERROR: in FATES settings file %s, line %d: %s%s%s\n", fs_file, fs_line, msg,
		(what != NULL) ? ": " : "", (what != NULL) ? what : "");
	exit(EXIT_FAILURE);
}

/* fates_pftname from the FATES JSON parameter file: "fates_pftname": { ... "data": ["a", "b", ...] } */
static int fs_pft_names(const char *paramfile, char names[FS_MAXPFT][FS_NAMELEN])
{
	FILE *f;
	long n;
	char *buf, *p, *q;
	int k = 0;
	if ((f = fopen(paramfile, "r")) == NULL) {
		fprintf(stderr, "FATAL ERROR: cannot open FATES parameter file %s for PFT names\n", paramfile);
		exit(EXIT_FAILURE);
	}
	fseek(f, 0, SEEK_END); n = ftell(f); fseek(f, 0, SEEK_SET);
	buf = (char *) malloc(n + 1);
	if ((buf == NULL) || (fread(buf, 1, n, f) != (size_t) n)) {
		fprintf(stderr, "FATAL ERROR: cannot read FATES parameter file %s\n", paramfile);
		exit(EXIT_FAILURE);
	}
	buf[n] = '\0';
	fclose(f);
	if (((p = strstr(buf, "\"fates_pftname\"")) == NULL) || ((p = strstr(p, "\"data\"")) == NULL)
	    || ((p = strchr(p, '[')) == NULL) || ((q = strchr(p, ']')) == NULL)) {
		fprintf(stderr, "FATAL ERROR: no fates_pftname data in FATES parameter file %s\n", paramfile);
		exit(EXIT_FAILURE);
	}
	*q = '\0';
	while ((p = strchr(p, '"')) != NULL) {
		char *e = strchr(p + 1, '"');
		int len;
		if (e == NULL) break;
		len = (int) (e - p - 1);
		while ((len > 0) && isspace((unsigned char) p[len])) len--;   /* names may be blank-padded */
		if ((k >= FS_MAXPFT) || (len >= FS_NAMELEN)) {
			fprintf(stderr, "FATAL ERROR: more than %d PFTs or a PFT name longer than %d in %s\n",
				FS_MAXPFT, FS_NAMELEN - 1, paramfile);
			exit(EXIT_FAILURE);
		}
		strncpy(names[k], p + 1, len);
		names[k][len] = '\0';
		k++;
		p = e + 1;
	}
	free(buf);
	return(k);
}

static int fs_pft_index(const char *name, char names[FS_MAXPFT][FS_NAMELEN], int npft)
{
	int k;
	for (k = 0; k < npft; k++)
		if (strcmp(name, names[k]) == 0) return(k);
	fs_fatal("unknown PFT (not in fates_pftname of the parameter file)", name);
	return(-1);
}

static double fs_number(const char *tok, const char *what)
{
	char *end;
	double v;
	if (tok == NULL) fs_fatal("missing value for", what);
	v = strtod(tok, &end);
	if ((end == tok) || (*end != '\0')) fs_fatal("not a number", tok);
	return(v);
}

void read_fates_settings(struct command_line_object *cl, char *filename)
{
	FILE *f;
	char line[4096], *kw, *tok, *save;
	char names[FS_MAXPFT][FS_NAMELEN];
	int npft, seen_regen = 0, seen_dayl = 0, seen_disp = 0, seen_minn = 0, seen_l2fr = 0, seen_browse = 0, seen_supp = 0,
	    seen_nsub = 0, seen_leb = 0, seen_grad = 0, seen_can = 0, seen_evg = 0;

	strncpy(fs_file, filename, FILEPATH_LEN - 1);
	fs_file[FILEPATH_LEN - 1] = '\0';
	if ((f = fopen(filename, "r")) == NULL) {
		fprintf(stderr, "FATAL ERROR: cannot open FATES settings file %s\n", filename);
		exit(EXIT_FAILURE);
	}
	npft = fs_pft_names(cl->fates_paramfile, names);
	fprintf(stderr, "FATES settings file %s (%d PFTs in %s)\n", filename, npft, cl->fates_paramfile);
	fs_line = 0;
	while (fgets(line, sizeof(line), f) != NULL) {
		fs_line++;
		if ((tok = strchr(line, '#')) != NULL) *tok = '\0';
		if ((kw = strtok_r(line, " \t\r\n", &save)) == NULL) continue;

		if (strcmp(kw, "regeneration_model") == 0) {
			if (seen_regen++) fs_fatal("keyword given twice", kw);
			tok = strtok_r(NULL, " \t\r\n", &save);
			if ((tok != NULL) && (strcmp(tok, "trs") == 0)) cl->demog_trs = 1;
			else if ((tok != NULL) && (strcmp(tok, "default") == 0)) cl->demog_trs = 0;
			else fs_fatal("regeneration_model must be default or trs", tok);
		}
		else if (strcmp(kw, "daylength_factor") == 0) {
			if (seen_dayl++) fs_fatal("keyword given twice", kw);
			tok = strtok_r(NULL, " \t\r\n", &save);
			if ((tok != NULL) && (strcmp(tok, "on") == 0)) cl->demog_dayl = 1;
			else if ((tok != NULL) && (strcmp(tok, "off") == 0)) cl->demog_dayl = 0;
			else fs_fatal("daylength_factor must be on or off", tok);
		}
		else if (strcmp(kw, "disperse_cell") == 0) {
			if (seen_disp++) fs_fatal("keyword given twice", kw);
			cl->demog_disperse_cell = fs_number(strtok_r(NULL, " \t\r\n", &save), kw);
			if (cl->demog_disperse_cell <= 0.0) fs_fatal("disperse_cell must be > 0 (m per flow-table unit)", NULL);
			cl->demog_disperse = 1;
		}
		else if (strcmp(kw, "min_n") == 0) {
			if (seen_minn++) fs_fatal("keyword given twice", kw);
			cl->demog_min_n = fs_number(strtok_r(NULL, " \t\r\n", &save), kw);
		}
		else if (strcmp(kw, "l2fr_max") == 0) {
			if (seen_l2fr++) fs_fatal("keyword given twice", kw);
			cl->demog_l2fr_max = fs_number(strtok_r(NULL, " \t\r\n", &save), kw);
		}
		else if (strcmp(kw, "browse") == 0) {
			char *pft, *s2;
			if (seen_browse++) fs_fatal("keyword given twice", kw);
			cl->demog_browse_rate = fs_number(strtok_r(NULL, " \t\r\n", &save), "browse rate");
			cl->demog_browse_height = fs_number(strtok_r(NULL, " \t\r\n", &save), "browse height");
			if ((tok = strtok_r(NULL, " \t\r\n", &save)) == NULL) fs_fatal("browse needs a PFT list", NULL);
			cl->demog_browse_mask = 0;
			for (pft = strtok_r(tok, ",", &s2); pft != NULL; pft = strtok_r(NULL, ",", &s2))
				cl->demog_browse_mask |= (1 << fs_pft_index(pft, names, npft));
		}
		else if (strcmp(kw, "suppress") == 0) {
			int k;
			if (seen_supp++) fs_fatal("keyword given twice", kw);
			cl->demog_supp_gcrit = fs_number(strtok_r(NULL, " \t\r\n", &save), "suppress g_crit");
			cl->demog_supp_dbhmax = fs_number(strtok_r(NULL, " \t\r\n", &save), "suppress dbh_max");
			tok = strtok_r(NULL, " \t\r\n", &save);
			cl->demog_supp_minlayer = (int) fs_number(tok, "suppress min canopy layer");
			if ((cl->demog_supp_minlayer < 1) || ((double) cl->demog_supp_minlayer != strtod(tok, NULL)))
				fs_fatal("suppress min canopy layer must be an integer >= 1", tok);
			cl->demog_supp_npft = npft;
			for (k = 0; k < npft; k++) cl->demog_supp_rate[k] = 0.0;
			k = 0;
			while ((tok = strtok_r(NULL, " \t\r\n", &save)) != NULL) {
				char *colon = strchr(tok, ':');
				if (colon == NULL) fs_fatal("suppress rates must be <pft>:<rate>", tok);
				*colon = '\0';
				cl->demog_supp_rate[fs_pft_index(tok, names, npft)] = fs_number(colon + 1, "suppress rate");
				k++;
			}
			if (k == 0) fs_fatal("suppress needs at least one <pft>:<rate>", NULL);
		}
		else if (strcmp(kw, "mort_disturb") == 0) {
			char *id, *s2;
			double frac = fs_number(strtok_r(NULL, " \t\r\n", &save), "mort_disturb fraction");
			if ((frac < 0.0) || (frac > 1.0)) fs_fatal("mort_disturb fraction must be in 0-1", NULL);
			if ((tok = strtok_r(NULL, " \t\r\n", &save)) == NULL) fs_fatal("mort_disturb needs a patch ID list", NULL);
			cl->demog_mdist_frac = frac;
			for (id = strtok_r(tok, ",", &s2); id != NULL; id = strtok_r(NULL, ",", &s2)) {
				if (cl->demog_mdist_n >= 256) fs_fatal("mort_disturb: at most 256 patches", NULL);
				cl->demog_mdist_pfrac[cl->demog_mdist_n] = frac;
				cl->demog_mdist_pid[cl->demog_mdist_n++] = (int) fs_number(id, "mort_disturb patch ID");
			}
		}
		else if (strcmp(kw, "daylight_substeps") == 0) {
			double v;
			if (seen_nsub++) fs_fatal("keyword given twice", kw);
			tok = strtok_r(NULL, " \t\r\n", &save);
			v = fs_number(tok, kw);
			if ((v < 1.0) || (v > 12.0) || (v != (double) (int) v))
				fs_fatal("daylight_substeps must be an integer from 1 to 12", tok);
			cl->demog_nsub = (int) v;
		}
		else if (strcmp(kw, "leaf_energy_balance") == 0) {
			if (seen_leb++) fs_fatal("keyword given twice", kw);
			tok = strtok_r(NULL, " \t\r\n", &save);
			if ((tok != NULL) && (strcmp(tok, "on") == 0)) cl->demog_leb = 1;
			else if ((tok != NULL) && (strcmp(tok, "off") == 0)) cl->demog_leb = 0;
			else fs_fatal("leaf_energy_balance must be on or off", tok);
		}
		else if (strcmp(kw, "ground_radiation") == 0) {
			if (seen_grad++) fs_fatal("keyword given twice", kw);
			tok = strtok_r(NULL, " \t\r\n", &save);
			if ((tok != NULL) && (strcmp(tok, "fates") == 0)) cl->demog_grad = 1;
			else if ((tok != NULL) && (strcmp(tok, "legacy") == 0)) cl->demog_grad = 0;
			else fs_fatal("ground_radiation must be legacy or fates", tok);
		}
		else if (strcmp(kw, "canopy_radiation_water") == 0) {
			if (seen_can++) fs_fatal("keyword given twice", kw);
			tok = strtok_r(NULL, " \t\r\n", &save);
			if ((tok != NULL) && (strcmp(tok, "fates") == 0)) cl->demog_canopy = 1;
			else if ((tok != NULL) && (strcmp(tok, "legacy") == 0)) cl->demog_canopy = 0;
			else fs_fatal("canopy_radiation_water must be legacy or fates", tok);
		}
		else if (strcmp(kw, "evergreen_seasonal") == 0) {
			/* legacy epc.leaf_turnover, epc.day_leafoff, epc.ndays_litfall, and the
			   spring flush (day of year, days); flush must start before the drop */
			int k;
			static const char *what[5] = {"evergreen_seasonal drop fraction", "evergreen_seasonal drop day",
				"evergreen_seasonal drop days", "evergreen_seasonal flush day", "evergreen_seasonal flush days"};
			if (seen_evg++) fs_fatal("keyword given twice", kw);
			for (k = 0; k < 5; k++)
				cl->demog_evg[k] = fs_number(strtok_r(NULL, " \t\r\n", &save), what[k]);
			if ((cl->demog_evg[0] < 0.0) || (cl->demog_evg[0] >= 1.0))
				fs_fatal("evergreen_seasonal drop fraction must be in 0 to <1", NULL);
			for (k = 1; k < 5; k++)
				if ((cl->demog_evg[k] < 1.0) || (cl->demog_evg[k] > 365.0) || (cl->demog_evg[k] != (double) (int) cl->demog_evg[k]))
					fs_fatal("evergreen_seasonal days must be whole days from 1 to 365", NULL);
			if (cl->demog_evg[3] + cl->demog_evg[4] > cl->demog_evg[1])
				fs_fatal("evergreen_seasonal flush must end before the drop starts", NULL);
			if (cl->demog_evg[1] + cl->demog_evg[2] > 366.0)
				fs_fatal("evergreen_seasonal drop must end within the year", NULL);
			cl->demog_evg_on = 1;
		}
		else
			fs_fatal("unknown keyword", kw);

		if (((tok = strtok_r(NULL, " \t\r\n", &save)) != NULL) && (strcmp(kw, "suppress") != 0))
			fs_fatal("unexpected extra value", tok);
	}
	fclose(f);
	if (cl->demog_canopy && !cl->demog_grad) {
		fprintf(stderr, "FATAL ERROR: FATES settings file %s: canopy_radiation_water fates needs ground_radiation fates "
			"(canopy and ground share the FATES light budget)\n", filename);
		exit(EXIT_FAILURE);
	}
	return;
} /*end read_fates_settings*/
