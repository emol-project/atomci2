/*
 * acorb -- radial functions of the basis and of the orbitals of an ATOMCI run,
 * as tables for plotting programs (gnuplot, matplotlib, spreadsheets).
 *
 *   acorb --ao fort.18 --basis-only                 [options]   the basis functions
 *   acorb --ao fort.18 --vec fort.21                [options]   the orbitals of TR (WRTCP)
 *   acorb --ao fort.18 --ivcs atom.NO [--set N]     [options]   a vector set of IVCS
 *   acorb --ivcs atom.NO --list-sets                            the sets of an IVCS file
 *
 * Writes <prefix>_orbitals.tsv (r, R, rR = r R, P = r^2 R^2 of each orbital chosen),
 * <prefix>_summary.json (norm, <r^p> from the basis-pair integrals, nodes, peak, ...),
 * and with --occ <prefix>_density.tsv (rho = sum n P, by l, core and valence).
 * The occupation numbers and orbital energies are not in the binary files: give
 * them with --occ, or use scripts/acorb/acorb.py, which reads them from the
 * printed output and also reads text basis files and subtracts two densities.
 * Both write the same files (docs/ORBITAL_EXPORT.md).
 *
 * Options:
 *   --grid linear|log   --rmin R  --rmax R  --nr N  --dr D (linear)  --h H (log, step in ln r)
 *   --select S:1,2 P:1-3 ...   --l-max L   --occ-min X
 *   --occ S:2,2 P:6 ...        --core S:1 ...   (occupations; core orbitals per l)
 *   --sign peak|outer|raw      --format tsv|csv   --columns R,rR,P   --digits D
 *   -o PREFIX (default acorb_out)
 */
#define _POSIX_C_SOURCE 200809L /* strdup, strtok_r */
#include "ac_basis.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char LETTERS[] = "SPDFGHIKLMNOQRTUVWXYZ";

static void die(const char *msg, const char *arg)
{
    fprintf(stderr, "acorb: %s%s%s\n", msg, arg ? " " : "", arg ? arg : "");
    exit(2);
}

static int letter_l(const char *s)
{
    if (!s[0] || (s[1] && s[1] != ':'))
        return -1;
    const char *p = strchr(LETTERS, s[0] >= 'a' && s[0] <= 'z' ? s[0] - 32 : s[0]);
    return p && *p ? (int)(p - LETTERS) : -1;
}

/* per l: a list of 1-based indices (select), values (occ) or one count (core) */
typedef struct {
    int set[AC_BASIS_MAXL];
    int n[AC_BASIS_MAXL];
    double *v[AC_BASIS_MAXL];
} per_l;

static void per_l_add(per_l *p, const char *item, int ranges, const char *opt)
{
    int l = letter_l(item);
    if (l < 0 || l >= AC_BASIS_MAXL)
        die("expected L:values, e.g. P:1,2, for", opt);
    p->set[l] = 1;
    char *s = strdup(item + 2), *save = NULL;
    for (char *t = strtok_r(s, ",", &save); t; t = strtok_r(NULL, ",", &save)) {
        double a, b;
        char *end;
        a = strtod(t, &end);
        b = a;
        if (ranges && *end == '-')
            b = strtod(end + 1, &end);
        if (*end || end == t)
            die("cannot read the value in", item);
        for (double x = a; x <= b; x += 1.0) {
            p->v[l] = realloc(p->v[l], (size_t)(p->n[l] + 1) * sizeof(double));
            p->v[l][p->n[l]++] = x;
        }
    }
    free(s);
}

/* numpy.trapezoid over the points k0..k1 */
static double trapz(const double *y, const double *x, int k0, int k1)
{
    double s = 0.0;
    for (int k = k0; k < k1; k++)
        s += (x[k + 1] - x[k]) * (y[k] + y[k + 1]) / 2.0;
    return s;
}

static int argmax(const double *y, int k0, int k1)
{
    int m = k0;
    for (int k = k0 + 1; k <= k1; k++)
        if (y[k] > y[m])
            m = k;
    return m;
}

static void put_num(FILE *f, double x)
{
    if (isnan(x) || isinf(x))
        fputs("null", f);
    else
        fprintf(f, "%.17g", x);
}

int main(int argc, char **argv)
{
    const char *ao = NULL, *vec = NULL, *ivcs = NULL, *prefix = "acorb_out";
    const char *grid = "linear", *sign = "peak", *format = "tsv", *columns = "R,rR,P";
    int basis_only = 0, list_sets = 0, want_set = 0, nr = 2001, lmax_out = -1, digits = 10;
    double rmin = -1.0, rmax = 10.0, dr = 0.0, hlog = 0.0, occ_min = -INFINITY;
    int have_occ_min = 0;
    per_l sel = {0}, occ = {0}, core = {0};
    int have_sel = 0;

    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
#define NEXT() (i + 1 < argc ? argv[++i] : (die("a value is missing after", a), ""))
        if (!strcmp(a, "--ao")) ao = NEXT();
        else if (!strcmp(a, "--vec")) vec = NEXT();
        else if (!strcmp(a, "--ivcs")) ivcs = NEXT();
        else if (!strcmp(a, "--set")) want_set = atoi(NEXT());
        else if (!strcmp(a, "--list-sets")) list_sets = 1;
        else if (!strcmp(a, "--basis-only")) basis_only = 1;
        else if (!strcmp(a, "--grid")) grid = NEXT();
        else if (!strcmp(a, "--rmin")) rmin = atof(NEXT());
        else if (!strcmp(a, "--rmax")) rmax = atof(NEXT());
        else if (!strcmp(a, "--nr")) nr = atoi(NEXT());
        else if (!strcmp(a, "--dr")) dr = atof(NEXT());
        else if (!strcmp(a, "--h")) hlog = atof(NEXT());
        else if (!strcmp(a, "--sign")) sign = NEXT();
        else if (!strcmp(a, "--format")) format = NEXT();
        else if (!strcmp(a, "--columns")) columns = NEXT();
        else if (!strcmp(a, "--digits")) digits = atoi(NEXT());
        else if (!strcmp(a, "--l-max")) lmax_out = atoi(NEXT());
        else if (!strcmp(a, "--occ-min")) occ_min = atof(NEXT()), have_occ_min = 1;
        else if (!strcmp(a, "-o") || !strcmp(a, "--output-prefix")) prefix = NEXT();
        else if (!strcmp(a, "--select") || !strcmp(a, "--occ") || !strcmp(a, "--core")) {
            per_l *p = a[2] == 's' ? &sel : a[3] == 'c' ? &occ : &core;
            have_sel |= p == &sel;
            if (i + 1 >= argc || argv[i + 1][0] == '-')
                die("values are missing after", a);
            while (i + 1 < argc && argv[i + 1][0] != '-')
                per_l_add(p, argv[++i], p == &sel, a);
        } else if (!strcmp(a, "--out") || !strcmp(a, "--bas") || !strcmp(a, "--diff-density"))
            die("this option is in scripts/acorb/acorb.py (the printed output, text basis files, "
                "density differences):", a);
        else if (!strcmp(a, "-h") || !strcmp(a, "--help")) {
            puts("usage: acorb --ao fort.18 (--basis-only | --vec fort.21 | --ivcs atom.NO [--set N])\n"
                 "             [--grid linear|log] [--rmin R] [--rmax R] [--nr N | --dr D | --h H]\n"
                 "             [--select S:1,2 P:1-3 ...] [--l-max L] [--occ S:2,2 P:6 ...] [--core S:1 ...]\n"
                 "             [--occ-min X] [--sign peak|outer|raw] [--format tsv|csv] [--columns R,rR,P]\n"
                 "             [--digits D] [-o PREFIX]\n"
                 "       acorb --ivcs atom.NO --list-sets\n"
                 "See docs/ORBITAL_EXPORT.md.");
            return 0;
        } else
            die("unknown option", a);
#undef NEXT
    }
    char err[512];

    if (list_sets) {
        if (!ivcs)
            die("--list-sets needs --ivcs", NULL);
        ac_ivcs_info info[200];
        int n = ac_ivcs_list(ivcs, info, 200, err, sizeof err);
        if (n < 0) {
            fprintf(stderr, "acorb: %s\n", err);
            return 1;
        }
        printf("IVCS file: %s (%d vector set(s))\n", ivcs, n);
        for (int k = 0; k < n && k < 200; k++) {
            char q[90];
            snprintf(q, sizeof q, "'%s'", info[k].name);
            printf("  SET %3d | %-40s |", info[k].nset, q);
            for (int l = 0; l < info[k].nsym; l++)
                printf(" %c:%d/%d", LETTERS[l], info[k].nob[l], info[k].nbf[l]);
            printf("\n");
        }
        return 0;
    }
    if (!ao)
        die("give the basis with --ao fort.18 (text basis files: scripts/acorb/acorb.py)", NULL);
    if (basis_only + !!vec + !!ivcs != 1)
        die("give exactly one of --basis-only, --vec, --ivcs", NULL);
    int linear = !strcmp(grid, "linear");
    if (!linear && strcmp(grid, "log"))
        die("--grid is linear or log, not", grid);
    if (strcmp(sign, "peak") && strcmp(sign, "outer") && strcmp(sign, "raw"))
        die("--sign is peak, outer or raw, not", sign);
    if (strcmp(format, "tsv") && strcmp(format, "csv"))
        die("--format is tsv or csv, not", format);
    int colR = 0, colrR = 0, colP = 0;
    {
        char *s = strdup(columns), *save = NULL;
        for (char *t = strtok_r(s, ",", &save); t; t = strtok_r(NULL, ",", &save)) {
            if (!strcmp(t, "R")) colR = 1;
            else if (!strcmp(t, "rR")) colrR = 1;
            else if (!strcmp(t, "P")) colP = 1;
            else die("--columns takes R, rR and P, not", t);
        }
        free(s);
    }
    if (digits < 1 || digits > 17)
        die("--digits is 1 to 17", NULL);
    const char *sep = strcmp(format, "csv") ? "\t" : ",";

    /* basis and vectors */
    ac_basis b;
    if (ac_basis_load_ao(&b, ao, err, sizeof err)) {
        fprintf(stderr, "acorb: %s\n", err);
        return 1;
    }
    char source[64], setname[96];
    int setno = 0;
    if (basis_only) {
        for (int l = 0; l < b.nl; l++) {
            int m = b.count[l];
            b.nob[l] = m;
            b.c[l] = calloc((size_t)m * m + 1, sizeof(double));
            for (int k = 0; k < m; k++)
                b.c[l][k + (size_t)k * m] = 1.0;
        }
        strcpy(source, "basis");
        strcpy(setname, "Contracted AO Basis");
    } else if (vec) {
        if (ac_basis_load_vec(&b, vec, err, sizeof err)) {
            fprintf(stderr, "acorb: %s\n", err);
            return 1;
        }
        strcpy(source, "wrtcp");
        const char *base = strrchr(vec, '/');
        snprintf(setname, sizeof setname, "%s", base ? base + 1 : vec);
    } else {
        ac_ivcs_info info;
        if (ac_basis_load_ivcs(&b, ivcs, want_set, &info, err, sizeof err)) {
            fprintf(stderr, "acorb: %s\n", err);
            return 1;
        }
        setno = info.nset;
        snprintf(source, sizeof source, "ivcs:set=%d", info.nset);
        snprintf(setname, sizeof setname, "%s", info.name);
    }

    /* grid (as numpy linspace / geomspace) */
    if (rmin < 0.0)
        rmin = linear ? 0.0 : 1e-5;
    if (!linear && rmin <= 0.0)
        rmin = 1e-5;
    if (linear && dr > 0.0)
        nr = (int)llround((rmax - rmin) / dr) + 1;
    if (!linear && hlog > 0.0)
        nr = (int)floor(log(rmax / rmin) / hlog) + 1;
    if (nr < 2 || rmax <= rmin)
        die("the grid needs rmax > rmin and at least 2 points", NULL);
    double *r = malloc((size_t)nr * sizeof *r);
    for (int k = 0; k < nr; k++) {
        if (linear)
            r[k] = rmin + k * ((rmax - rmin) / (nr - 1));
        else if (hlog > 0.0)
            r[k] = rmin * exp(k * hlog);
        else
            r[k] = rmin * exp(k * (log(rmax / rmin) / (nr - 1)));
    }
    if (linear || hlog <= 0.0)
        r[nr - 1] = rmax;

    /* occupations: --occ, padded with zeros */
    double *occv[AC_BASIS_MAXL] = {0};
    int has_density = 0;
    for (int l = 0; l < b.nl; l++) {
        if (!occ.set[l] || b.nob[l] == 0)
            continue;
        occv[l] = calloc((size_t)b.nob[l], sizeof(double));
        for (int k = 0; k < occ.n[l] && k < b.nob[l]; k++)
            occv[l][k] = occ.v[l][k];
        has_density = 1;
    }

    /* the basis on the grid, and the orbitals */
    double *bfv[AC_BASIS_MAXL] = {0};
    for (int l = 0; l < b.nl; l++) {
        bfv[l] = malloc(((size_t)b.count[l] * nr + 1) * sizeof(double));
        for (int mu = 0; mu < b.count[l]; mu++)
            for (int k = 0; k < nr; k++)
                bfv[l][(size_t)mu * nr + k] = ac_bfn_value(&b.bf[b.first[l] + mu], r[k]);
    }
    double *R = malloc((size_t)nr * sizeof *R);
    /* R of orbital k of l (raw sign) */
#define ORBITAL(l, k)                                                                           \
    do {                                                                                        \
        const double *col_ = &b.c[l][(size_t)(k) * b.count[l]];                                \
        for (int q_ = 0; q_ < nr; q_++) R[q_] = 0.0;                                            \
        for (int mu_ = 0; mu_ < b.count[l]; mu_++)                                              \
            for (int q_ = 0; q_ < nr; q_++)                                                     \
                R[q_] += col_[mu_] * bfv[l][(size_t)mu_ * nr + q_];                             \
    } while (0)

    /* densities: every orbital with an occupation, whatever is selected */
    double *rho = calloc((size_t)nr, sizeof *rho), *rcore = calloc((size_t)nr, sizeof *rho),
           *rval = calloc((size_t)nr, sizeof *rho);
    double *rhol[AC_BASIS_MAXL] = {0}, ne = 0.0;
    int have_core = 0;
    for (int l = 0; l < AC_BASIS_MAXL; l++) have_core |= core.set[l];
    if (has_density)
        for (int l = 0; l < b.nl; l++) {
            if (!occv[l])
                continue;
            rhol[l] = calloc((size_t)nr, sizeof(double));
            int nc = core.set[l] ? (int)core.v[l][0] : 0;
            for (int k = 0; k < b.nob[l]; k++) {
                double n = occv[l][k];
                if (n == 0.0)
                    continue;
                ORBITAL(l, k);
                for (int q = 0; q < nr; q++) {
                    double P = (r[q] * R[q]) * (r[q] * R[q]);
                    rhol[l][q] += n * P;
                    rho[q] += n * P;
                    if (k < nc) rcore[q] += n * P;
                    else rval[q] += n * P;
                }
                ne += n;
            }
        }

    /* the orbitals chosen */
    char path[4096];
    snprintf(path, sizeof path, "%s_orbitals.%s", prefix, format);
    FILE *fo = fopen(path, "w");
    snprintf(path, sizeof path, "%s_summary.json", prefix);
    FILE *fj = fopen(path, "w");
    if (!fo || !fj) {
        fprintf(stderr, "acorb: cannot write %s_*\n", prefix);
        return 1;
    }
    int ncol = 0, norb = 0, cap = 64;
    double **cols = malloc((size_t)cap * sizeof *cols);
    char **heads = malloc((size_t)cap * sizeof *heads);
    fprintf(fj, "{\n  \"basis_type\": \"%s\",\n  \"z\": ", b.gto ? "GTO" : "STO");
    put_num(fj, b.z);
    fprintf(fj, ",\n  \"nbf_by_l\": {");
    for (int l = 0; l < b.nl; l++)
        fprintf(fj, "%s\"%c\": %d", l ? ", " : "", LETTERS[l], b.count[l]);
    fprintf(fj, "},\n  \"source\": \"%s\",\n  \"set_name\": \"", source);
    for (const char *p = setname; *p; p++)
        fprintf(fj, *p == '"' || *p == '\\' ? "\\%c" : "%c", *p);
    fprintf(fj, "\",\n  \"set_number\": ");
    if (setno || ivcs) fprintf(fj, "%d", setno);
    else fputs("null", fj);
    fprintf(fj, ",\n  \"sign_convention\": \"%s\",\n  \"grid\": {\"type\": \"%s\", \"rmin\": ", sign, grid);
    put_num(fj, r[0]);
    fprintf(fj, ", \"rmax\": ");
    put_num(fj, r[nr - 1]);
    fprintf(fj, ", \"nr\": %d},\n  \"total_electrons\": ", nr);
    if (has_density) put_num(fj, ne);
    else fputs("null", fj);
    fprintf(fj, ",\n  \"orbitals\": [");

    for (int l = 0; l < AC_BASIS_MAXL; l++)
        if ((sel.set[l] && (l >= b.nl || b.nob[l] == 0)) || (occ.set[l] && (l >= b.nl || b.nob[l] == 0))) {
            fprintf(stderr, "acorb: %s names %c, which has no orbitals here\n", sel.set[l] ? "--select" : "--occ",
                    LETTERS[l]);
            return 1;
        }
    double *P = malloc((size_t)nr * sizeof *P);
    for (int l = 0; l < b.nl; l++) {
        if (b.nob[l] == 0 || (lmax_out >= 0 && l > lmax_out) || (have_sel && !sel.set[l]))
            continue;
        int nk = have_sel ? sel.n[l] : b.nob[l];
        for (int t = 0; t < nk; t++) {
            int k = have_sel ? (int)sel.v[l][t] - 1 : t;
            if (k < 0 || k >= b.nob[l]) {
                fprintf(stderr, "acorb: orbital %c%d is not there (1..%d)\n", LETTERS[l], k + 1, b.nob[l]);
                return 1;
            }
            int has_occ = occv[l] != NULL;
            double n = has_occ ? occv[l][k] : 0.0;
            if (have_occ_min && (!has_occ || n < occ_min))
                continue;
            ORBITAL(l, k);
            /* sign */
            if (strcmp(sign, "raw")) {
                int flip = 0;
                double umax = 0.0;
                int kmax = 0;
                for (int q = 0; q < nr; q++)
                    if (fabs(r[q] * R[q]) > umax) umax = fabs(r[q] * R[q]), kmax = q;
                if (!strcmp(sign, "peak"))
                    flip = r[kmax] * R[kmax] < 0.0;
                else if (umax > 0.0) {
                    int last = -1;
                    for (int q = 0; q < nr; q++)
                        if (fabs(r[q] * R[q]) >= 0.05 * umax) last = q;
                    flip = last >= 0 && r[last] * R[last] < 0.0;
                }
                if (flip)
                    for (int q = 0; q < nr; q++) R[q] = -R[q];
            }
            char label[16];
            snprintf(label, sizeof label, "%c%d", LETTERS[l], k + 1);
            for (int w = 0; w < 3; w++) {
                if ((w == 0 && !colR) || (w == 1 && !colrR) || (w == 2 && !colP))
                    continue;
                if (ncol + 1 >= cap) {
                    cap *= 2;
                    cols = realloc(cols, (size_t)cap * sizeof *cols);
                    heads = realloc(heads, (size_t)cap * sizeof *heads);
                }
                double *v = malloc((size_t)nr * sizeof *v);
                for (int q = 0; q < nr; q++)
                    v[q] = w == 0 ? R[q] : w == 1 ? r[q] * R[q] : (r[q] * R[q]) * (r[q] * R[q]);
                cols[ncol] = v;
                heads[ncol] = malloc(24);
                snprintf(heads[ncol], 24, "%s_%s", w == 0 ? "R" : w == 1 ? "rR" : "P", label);
                ncol++;
            }
            /* diagnostics */
            for (int q = 0; q < nr; q++) P[q] = (r[q] * R[q]) * (r[q] * R[q]);
            const double *col = &b.c[l][(size_t)k * b.count[l]];
            double mom[5]; /* p = 0, 1, 2, -1, -3 */
            const int pw[5] = {0, 1, 2, -1, -3};
            for (int j = 0; j < 5; j++) {
                mom[j] = 0.0;
                if (pw[j] == -3 && l == 0)
                    continue;
                for (int mu = 0; mu < b.count[l]; mu++) {
                    if (col[mu] == 0.0)
                        continue;
                    for (int nu = 0; nu < b.count[l]; nu++)
                        if (col[nu] != 0.0)
                            mom[j] += col[mu] * col[nu] *
                                      ac_bfn_moment(&b.bf[b.first[l] + mu], &b.bf[b.first[l] + nu], pw[j]);
                }
            }
            int kp = argmax(P, 0, nr - 1);
            fprintf(fj, "%s\n    {\"label\": \"%s\", \"sym\": \"%c\", \"l\": %d, \"index\": %d, \"source\": \"%s\", \"occ\": ",
                    norb ? "," : "", label, LETTERS[l], l, k + 1, source);
            if (has_occ) put_num(fj, n);
            else fputs("null", fj);
            fprintf(fj, ", \"eval_hartree\": null,\n     \"norm_analytic\": ");
            put_num(fj, mom[0]);
            fprintf(fj, ", \"norm_grid\": ");
            put_num(fj, trapz(P, r, 0, nr - 1));
            fprintf(fj, ", \"r_mean\": ");
            put_num(fj, mom[1]);
            fprintf(fj, ", \"r2_mean\": ");
            put_num(fj, mom[2]);
            fprintf(fj, ", \"r_rms\": ");
            put_num(fj, sqrt(mom[2] > 0.0 ? mom[2] : 0.0));
            fprintf(fj, ", \"rinv_mean\": ");
            put_num(fj, mom[3]);
            fprintf(fj, ", \"r_m3_mean\": ");
            if (l >= 1) put_num(fj, mom[4]);
            else fputs("null", fj);
            fprintf(fj, ",\n     \"r_peak\": ");
            put_num(fj, r[kp]);
            fprintf(fj, ", \"P_peak\": ");
            put_num(fj, P[kp]);
            /* nodes beyond 0.01 bohr, where |r R| is not negligible */
            fprintf(fj, ", \"nodes\": [");
            int nn = 0;
            double rn = 0.0;
            for (int q = 0; q + 1 < nr; q++) {
                if (r[q] <= 0.01)
                    continue;
                double x = -1.0;
                if (R[q] == 0.0 && fabs(r[q] * R[q]) > 1e-3)
                    x = r[q];
                else if (R[q] * R[q + 1] < 0.0 &&
                         fmax(fabs(r[q] * R[q]), fabs(r[q + 1] * R[q + 1])) > 1e-3) {
                    double t2 = fabs(R[q]) / (fabs(R[q]) + fabs(R[q + 1]));
                    x = r[q] + t2 * (r[q + 1] - r[q]);
                }
                if (x >= 0.0) {
                    fprintf(fj, "%s", nn ? ", " : "");
                    put_num(fj, x);
                    nn++;
                    rn = x;
                }
            }
            fprintf(fj, "],\n     \"in_out_split\": ");
            if (nn) {
                int qi = -1, qo = nr;
                for (int q = 0; q < nr; q++) {
                    if (r[q] <= rn) qi = q;
                    if (r[q] >= rn && qo == nr) qo = q;
                }
                fprintf(fj, "{\"node_r\": ");
                put_num(fj, rn);
                fprintf(fj, ", \"prob_inner\": ");
                put_num(fj, qi >= 0 ? trapz(P, r, 0, qi) : 0.0);
                fprintf(fj, ", \"prob_outer\": ");
                put_num(fj, qo < nr ? trapz(P, r, qo, nr - 1) : 0.0);
                fprintf(fj, ", \"r_peak_inner\": ");
                put_num(fj, qi >= 0 ? r[argmax(P, 0, qi)] : 0.0);
                fprintf(fj, ", \"r_peak_outer\": ");
                put_num(fj, qo < nr ? r[argmax(P, qo, nr - 1)] : 0.0);
                fprintf(fj, "}");
            } else
                fputs("null", fj);
            fprintf(fj, ",\n     \"tail_prob\": {");
            const double rc[4] = {1.5, 2.0, 3.0, 4.0};
            for (int j = 0; j < 4; j++) {
                int q0 = 0;
                while (q0 < nr && r[q0] < rc[j]) q0++;
                fprintf(fj, "%s\"%.1f\": ", j ? ", " : "", rc[j]);
                put_num(fj, q0 < nr ? trapz(P, r, q0, nr - 1) : 0.0);
            }
            fprintf(fj, "}");
            if (basis_only) {
                const ac_bfn *f = &b.bf[b.first[l] + k];
                fprintf(fj, ",\n     \"n_pqn\": %d, \"nprim\": %d, \"alphas\": [", f->n, f->nprim);
                for (int j = 0; j < f->nprim; j++) {
                    fprintf(fj, "%s", j ? ", " : "");
                    put_num(fj, f->alpha[j]);
                }
                fprintf(fj, "]");
            }
            fprintf(fj, "}");
            norb++;
        }
    }
    fprintf(fj, "\n  ]\n}\n");
    fclose(fj);

    /* the tables */
    char rfmt[16], vfmt[16];
    snprintf(vfmt, sizeof vfmt, "%%.%de", digits);
    if (linear) strcpy(rfmt, "%.8f");
    else snprintf(rfmt, sizeof rfmt, "%%.%de", digits);
    fprintf(fo, "# generator: acorb\n# basis_type: %s  Z: %g  source: %s (%s)\n", b.gto ? "GTO" : "STO",
            b.z, source, setname);
    fprintf(fo, "# sign_convention: %s  grid: %s rmin=%.6g rmax=%.6g nr=%d\n", sign, grid, r[0], r[nr - 1], nr);
    fprintf(fo, "# units: r in bohr, R in bohr^(-3/2), rR in bohr^(-1/2), P=r^2*R^2 in bohr^(-1)\n");
    fprintf(fo, "r_bohr");
    for (int j = 0; j < ncol; j++) fprintf(fo, "%s%s", sep, heads[j]);
    fprintf(fo, "\n");
    for (int q = 0; q < nr; q++) {
        fprintf(fo, rfmt, r[q]);
        for (int j = 0; j < ncol; j++) {
            fputs(sep, fo);
            fprintf(fo, vfmt, cols[j][q]);
        }
        fputc('\n', fo);
    }
    fclose(fo);
    printf("Exported %d orbitals -> %s_orbitals.%s\n", norb, prefix, format);

    if (has_density) {
        snprintf(path, sizeof path, "%s_density.%s", prefix, format);
        FILE *fd = fopen(path, "w");
        if (!fd) {
            fprintf(stderr, "acorb: cannot write %s\n", path);
            return 1;
        }
        fprintf(fd, "# generator: acorb\n# basis_type: %s  Z: %g  source: %s\n", b.gto ? "GTO" : "STO", b.z, source);
        fprintf(fd, "# units: r in bohr, rho in bohr^(-1) (integral_0^inf rho(r) dr = N_electrons)\n");
        fprintf(fd, "# total_electrons_occ_sum: %.8f  integral_on_grid: %.8f\n", ne, trapz(rho, r, 0, nr - 1));
        fprintf(fd, "r_bohr%srho_total", sep);
        if (have_core) fprintf(fd, "%srho_core%srho_valence", sep, sep);
        for (int l = 0; l < b.nl; l++)
            if (rhol[l]) fprintf(fd, "%srho_%c", sep, LETTERS[l]);
        fputc('\n', fd);
        for (int q = 0; q < nr; q++) {
            fprintf(fd, rfmt, r[q]);
            fputs(sep, fd);
            fprintf(fd, vfmt, rho[q]);
            if (have_core) {
                fputs(sep, fd);
                fprintf(fd, vfmt, rcore[q]);
                fputs(sep, fd);
                fprintf(fd, vfmt, rval[q]);
            }
            for (int l = 0; l < b.nl; l++)
                if (rhol[l]) {
                    fputs(sep, fd);
                    fprintf(fd, vfmt, rhol[l][q]);
                }
            fputc('\n', fd);
        }
        fclose(fd);
        printf("Exported radial density (Ne=%.6f) -> %s\n", ne, path);
    }
    printf("Exported summary diagnostics -> %s_summary.json\n", prefix);
    return 0;
}
