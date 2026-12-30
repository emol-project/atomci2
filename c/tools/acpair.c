/*
 * acpair.c -- pair densities from a file of ac2rdm and the orbitals of the
 * run, as tables for plotting programs.
 *
 *   acpair --ao fort.18 --vec fort.21 --rdm2 atom.2RDM
 *          [--ref FILE [--ref-vec fort.21]] [--core S:1,2 P:1 ... | --core none]
 *          [--r1 R | --r1 peak | --r1 mean] [--rmax R] [--nr N]
 *          [--ntheta N] [--ntheta2 N] [--radial] [--digits D] [-o PREFIX]
 *
 * With E_ee = sum Gamma^k(ij;pq) R^k(ij;pq), the density of pairs is
 *   rho2(r1, r2, theta) = sum_k (2k+1) P_k(cos theta)
 *       sum Gamma^k(ij;pq) r1^2 R_i R_p(r1) r2^2 R_j R_q(r2)
 * (made symmetric in the two electrons) with the volume element
 * dr1 dr2 (sin theta / 2) dtheta; its integral is N(N-1)/2. For an open shell
 * it is the average over the directions of L and S. --ref is a second file
 * of ac2rdm, usually the Hartree-Fock one; the differences are
 * --rdm2 minus --ref. The valence pairs are those without a core orbital: the
 * shells closed in every CSF (CLOSED_SHELLS of the file), or the orbitals
 * listed by --core, numbered within each l as in fort.21, where 1s need not
 * be the first.
 *
 * Writes PREFIX_angular.tsv, PREFIX_2d_hole.tsv, PREFIX_radial.tsv (--radial)
 * and PREFIX_pair_summary.json; docs/PAIR_DENSITY.md.
 */
#define _POSIX_C_SOURCE 200809L /* getline */
#include "ac_basis.h"
#include "ac_radial.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define KMAX (2 * AC_BASIS_MAXL)
static const char LETTERS[] = "SPDFGHIKLMNOQRTUVWXYZ";
static const double PI = 3.14159265358979323846;

static void die(const char *msg, const char *arg)
{
    fprintf(stderr, "acpair: %s%s%s\n", msg, arg ? " " : "", arg ? arg : "");
    exit(2);
}

static void *need(void *p)
{
    if (!p) {
        fprintf(stderr, "acpair: out of memory\n");
        exit(1);
    }
    return p;
}

/* one element: pair densities p = (i,p) of electron 1 and q = (j,q) of 2 */
typedef struct {
    int p, q, k, val; /* val: no core orbital */
    double g;
} row;

/* a file of ac2rdm with its orbitals, and what is derived from them */
typedef struct {
    const char *path;
    double nel, etot, eee;
    ac_basis b;
    int nmo, first[AC_BASIS_MAXL];
    int *lmo, *core, ncore;
    long n;
    row *r;
    int np, *pa, *pb;       /* the pair densities that occur: orbitals a <= b */
    int *pid;               /* [nmo * nmo] -> pair, -1 when absent */
    double *S;              /* [np] int R_a R_b r^2 dr */
    double *gam;            /* [nmo * nmo] one-particle density, a <= b */
    double A[2][KMAX + 1];  /* total, valence */
    int kmax;
    double eq, orth, nval;  /* E_ee by quadrature, |<a|b> - 1|, valence electrons */
} dens;

static int pair_id(dens *d, int a, int b)
{
    if (a > b) {
        int t = a;
        a = b;
        b = t;
    }
    int *id = &d->pid[a * d->nmo + b];
    if (*id < 0) {
        if (d->np % 1024 == 0) {
            d->pa = need(realloc(d->pa, (size_t)(d->np + 1024) * sizeof *d->pa));
            d->pb = need(realloc(d->pb, (size_t)(d->np + 1024) * sizeof *d->pb));
        }
        d->pa[d->np] = a;
        d->pb[d->np] = b;
        *id = d->np++;
    }
    return *id;
}

static double overlap(const dens *d, int a, int b)
{
    int la = d->lmo[a], lb = d->lmo[b], ma = d->b.count[la], mb = d->b.count[lb];
    const double *ca = d->b.c[la] + (size_t)(a - d->first[la]) * ma;
    const double *cb = d->b.c[lb] + (size_t)(b - d->first[lb]) * mb;
    double s = 0.0;
    for (int i = 0; i < ma; i++)
        for (int j = 0; j < mb; j++)
            s += ca[i] * cb[j] *
                 ac_bfn_moment(&d->b.bf[d->b.first[la] + i], &d->b.bf[d->b.first[lb] + j], 0);
    return s;
}

static int by_kp(const void *a, const void *b)
{
    const row *x = a, *y = b;
    return x->k != y->k ? x->k - y->k : x->p - y->p;
}

/* the core orbitals given by --core: mode 0 not given, 1 a list, 2 none */
typedef struct {
    int mode, n, l[200], i[200];
} core_list;

static void load(dens *d, const char *path, const char *ao, const char *vec, const core_list *cl)
{
    char err[512];
    memset(d, 0, sizeof *d);
    d->path = path;
    if (ac_basis_load(&d->b, ao, vec, err, sizeof err)) {
        fprintf(stderr, "acpair: %s\n", err);
        exit(1);
    }
    for (int l = 0; l < d->b.nl; l++) {
        d->first[l] = d->nmo;
        d->nmo += d->b.nob[l];
    }
    size_t m = (size_t)d->nmo;
    d->lmo = need(malloc((m + 1) * sizeof *d->lmo));
    d->core = need(calloc(m + 1, sizeof *d->core));
    d->gam = need(calloc(m * m + 1, sizeof *d->gam));
    d->pid = need(malloc((m * m + 1) * sizeof *d->pid));
    for (size_t i = 0; i < m * m; i++)
        d->pid[i] = -1;
    for (int l = 0; l < d->b.nl; l++)
        for (int i = 0; i < d->b.nob[l]; i++)
            d->lmo[d->first[l] + i] = l;
    for (int x = 0; cl->mode == 1 && x < cl->n; x++) {
        if (cl->l[x] >= d->b.nl || cl->i[x] > d->b.nob[cl->l[x]])
            die("--core names an orbital that is not in", vec);
        d->core[d->first[cl->l[x]] + cl->i[x] - 1] = 1;
    }

    FILE *f = fopen(path, "r");
    if (!f)
        die("cannot open", path);
    char *line = NULL;
    size_t cap = 0;
    long nnz = -1, room = 0;
    int unique = 0, head = 0, sum = 0;
    d->nel = d->etot = d->eee = NAN;
    while (getline(&line, &cap, f) > 0) {
        if (line[0] == '#') {
            char *s;
            if (strstr(line, "ATOMCI2_2RDM")) head = 1;
            if (strstr(line, "STORAGE_MODE: CANONICAL_UNIQUE")) unique = 1;
            if (strstr(line, "SPIN: SUM")) sum = 1;
            if (!strncmp(line, "# TITLE:", 8)) continue;
            if ((s = strstr(line, "NELEC:"))) d->nel = atof(s + 6);
            if ((s = strstr(line, "ENERGY_TOT:"))) d->etot = atof(s + 11);
            if ((s = strstr(line, "ENERGY_EE:"))) d->eee = atof(s + 10);
            if ((s = strstr(line, "NNZ:"))) nnz = atol(s + 4);
            if ((s = strstr(line, "CLOSED_SHELLS:")) && cl->mode == 0) {
                int l, i, m;
                for (s += 14; sscanf(s, " %d,%d%n", &l, &i, &m) == 2; s += m) {
                    if (l < 0 || l >= d->b.nl || i < 1 || i > d->b.nob[l])
                        die("a closed shell that the vector file does not have in", path);
                    d->core[d->first[l] + i - 1] = 1;
                }
            }
            if ((s = strstr(line, "NOB:"))) {
                s += 4;
                for (int l = 0; l < d->b.nl; l++)
                    if (strtol(s, &s, 10) != d->b.nob[l])
                        die("the orbitals per l of the density and of the vector file differ:", path);
            }
            continue;
        }
        int li, i, lj, j, lp, p, lq, q, k;
        double g;
        if (sscanf(line, "%d %d %d %d %d %d %d %d %d %lf", &li, &i, &lj, &j, &lp, &p, &lq, &q, &k,
                   &g) != 10)
            die("cannot read a line of", path);
        const int L[4] = {li, lp, lj, lq}, I[4] = {i, p, j, q};
        int o[4];
        for (int x = 0; x < 4; x++) {
            if (L[x] < 0 || L[x] >= d->b.nl || I[x] < 1 || I[x] > d->b.nob[L[x]])
                die("an orbital that the vector file does not have in", path);
            o[x] = d->first[L[x]] + I[x] - 1;
        }
        if (k < 0 || k > KMAX || k < abs(li - lp) || k > li + lp || k < abs(lj - lq) ||
            k > lj + lq || (li + lp + k) % 2 || (lj + lq + k) % 2)
            die("a multipole k that the orbitals do not allow in", path);
        if (d->n == room)
            d->r = need(realloc(d->r, (size_t)(room = 2 * room + 1024) * sizeof *d->r));
        d->r[d->n++] = (row){pair_id(d, o[0], o[1]), pair_id(d, o[2], o[3]), k,
                             !(d->core[o[0]] || d->core[o[1]] || d->core[o[2]] || d->core[o[3]]), g};
        if (k > d->kmax)
            d->kmax = k;
    }
    free(line);
    fclose(f);
    if (!head || !unique || !sum || isnan(d->nel) || isnan(d->eee) || d->nel < 2)
        die("not a spin-summed file of ac2rdm (STORAGE_MODE CANONICAL_UNIQUE):", path);
    if (nnz != d->n)
        die("the number of elements is not NNZ in", path);

    d->S = need(malloc((size_t)(d->np + 1) * sizeof *d->S));
    for (int p = 0; p < d->np; p++)
        d->S[p] = overlap(d, d->pa[p], d->pb[p]);
    for (int a = 0; a < d->nmo; a++)
        for (int b = a; b < d->nmo; b++)
            if (d->lmo[a] == d->lmo[b])
                d->orth = fmax(d->orth, fabs(overlap(d, a, b) - (a == b)));
    for (long e = 0; e < d->n; e++) {
        const row *r = &d->r[e];
        double t = r->g * d->S[r->p] * d->S[r->q];
        d->A[0][r->k] += t;
        if (r->val)
            d->A[1][r->k] += t;
        /* k = 0, one electron integrated: (N - 1) / 2 rho1 */
        if (r->k == 0) {
            double c = r->g / (d->nel - 1);
            d->gam[d->pa[r->p] * d->nmo + d->pb[r->p]] += c * d->S[r->q];
            d->gam[d->pa[r->q] * d->nmo + d->pb[r->q]] += c * d->S[r->p];
        }
    }
    for (int a = 0; a < d->nmo; a++) {
        double occ = d->gam[a * d->nmo + a];
        d->ncore += d->core[a];
        d->nval += d->core[a] ? 0.0 : occ;
        if (d->core[a] && occ < 1.9 * (2 * d->lmo[a] + 1)) {
            fprintf(stderr, "acpair: %s: orbital %c:%d is not a core orbital: it holds %.4f"
                            " electrons.\n  Orbitals with more than 95%% of a full shell:",
                    path, LETTERS[d->lmo[a]], a - d->first[d->lmo[a]] + 1, occ);
            for (int b = 0; b < d->nmo; b++)
                if (d->gam[b * d->nmo + b] > 1.9 * (2 * d->lmo[b] + 1))
                    fprintf(stderr, " %c:%d", LETTERS[d->lmo[b]], b - d->first[d->lmo[b]] + 1);
            fprintf(stderr, "\n");
            exit(2);
        }
    }

    /* E_ee from the orbitals: sum Gamma^k int int, by quadrature */
    ac_rgrid g;
    ac_radial rad;
    if (ac_rgrid_init(&g, AC_RGRID_RMIN, AC_RGRID_RMAX, AC_RGRID_H) ||
        ac_radial_build(&rad, &d->b, &g, err, sizeof err))
        die("the radial grid failed", NULL);
    qsort(d->r, (size_t)d->n, sizeof *d->r, by_kp);
    double *y = need(malloc((size_t)g.n * sizeof *y));
    for (long e = 0; e < d->n; e++) {
        const row *r = &d->r[e];
        if (!e || r[-1].k != r->k || r[-1].p != r->p)
            ac_radial_yk(&rad, r->k, d->pa[r->p], d->pb[r->p], y);
        d->eq += r->g * ac_radial_dot(&rad, d->pa[r->q], d->pb[r->q], y);
    }
    free(y);
    ac_radial_free(&rad);
    ac_rgrid_free(&g);
}

/* r^2 R_a R_b of every pair density at r: D[np] */
static void pair_values(const dens *d, double r, double *R, double *D)
{
    for (int l = 0; l < d->b.nl; l++) {
        int m = d->b.count[l];
        for (int i = 0; i < d->b.nob[l]; i++)
            R[d->first[l] + i] = 0.0;
        for (int mu = 0; mu < m; mu++) {
            double v = r * ac_bfn_value(&d->b.bf[d->b.first[l] + mu], r);
            for (int i = 0; i < d->b.nob[l]; i++)
                R[d->first[l] + i] += d->b.c[l][mu + (size_t)i * m] * v;
        }
    }
    for (int p = 0; p < d->np; p++)
        D[p] = R[d->pa[p]] * R[d->pb[p]];
}

/* the radial one-particle density at the point of D: total, valence */
static void rho1(const dens *d, const double *D, double out[2])
{
    out[0] = out[1] = 0.0;
    for (int p = 0; p < d->np; p++) {
        int a = d->pa[p], b = d->pb[p];
        double t = d->gam[a * d->nmo + b] * D[p];
        out[0] += t;
        if (!d->core[a] && !d->core[b])
            out[1] += t;
    }
}

/* with electron 1 at the point of D1: W[v][k * np + q], so that the
   coefficient of (2k+1) P_k at r2 is sum_q W D_q(r2) */
static void condition(const dens *d, const double *D1, double *W[2])
{
    size_t n = (size_t)(KMAX + 1) * d->np;
    memset(W[0], 0, n * sizeof(double));
    memset(W[1], 0, n * sizeof(double));
    for (long e = 0; e < d->n; e++) {
        const row *r = &d->r[e];
        size_t at = (size_t)r->k * d->np;
        double u = 0.5 * r->g * D1[r->p], v = 0.5 * r->g * D1[r->q];
        W[0][at + r->q] += u;
        W[0][at + r->p] += v;
        if (r->val) {
            W[1][at + r->q] += u;
            W[1][at + r->p] += v;
        }
    }
}

static void legendre(double x, double *P)
{
    P[0] = 1.0;
    P[1] = x;
    for (int k = 2; k <= KMAX; k++)
        P[k] = ((2 * k - 1) * x * P[k - 1] - (k - 1) * P[k - 2]) / k;
}

static FILE *create(const char *prefix, const char *suffix)
{
    char path[4096];
    snprintf(path, sizeof path, "%s%s", prefix, suffix);
    FILE *f = fopen(path, "w");
    if (!f)
        die("cannot write", path);
    printf("wrote %s\n", path);
    return f;
}

static void put(FILE *f, double x)
{
    if (isfinite(x))
        fprintf(f, "%.17g", x);
    else
        fputs("null", f);
}

/* the state's block of the JSON file */
static void summary(FILE *f, const char *name, const dens *d, int have_core)
{
    double pairs = d->nel * (d->nel - 1) / 2;
    fprintf(f, "  \"%s\": {\n    \"file\": \"", name);
    for (const char *s = d->path; *s; s++) {
        if (*s == '"' || *s == '\\')
            fputc('\\', f);
        fputc(*s, f);
    }
    fprintf(f, "\",\n    \"nelec\": %.0f", d->nel);
#define FIELD(key, x) (fprintf(f, ",\n    \"%s\": ", key), put(f, x))
    FIELD("energy_total", d->etot);
    FIELD("pair_trace_calc", d->A[0][0]);
    FIELD("pair_trace_exact", pairs);
    FIELD("pair_trace_err", d->A[0][0] - pairs);
    FIELD("e_ee_from_2rdm", d->eq);
    FIELD("e_ee_from_ci", d->eee);
    FIELD("e_ee_err", d->eq - d->eee);
    FIELD("orthonormality_err", d->orth);
    FIELD("r12_inv_mean", d->eq / d->A[0][0]);
    FIELD("cos_theta12_total", d->A[0][1] / d->A[0][0]);
    if (have_core) {
        fprintf(f, ",\n    \"core\": [");
        for (int a = 0, c = 0; a < d->nmo; a++)
            if (d->core[a])
                fprintf(f, "%s\"%c:%d\"", c++ ? ", " : "", LETTERS[d->lmo[a]],
                        a - d->first[d->lmo[a]] + 1);
        fputc(']', f);
        FIELD("nelec_valence", d->nval);
        FIELD("pair_trace_valence", d->A[1][0]);
        FIELD("cos_theta12_valence", d->A[1][0] > 1e-12 ? d->A[1][1] / d->A[1][0] : NAN);
    }
    for (int v = 0; v <= have_core; v++) {
        fprintf(f, ",\n    \"A_k%s\": [", v ? "_valence" : "");
        for (int k = 0; k <= d->kmax; k++) {
            fputs(k ? ", " : "", f);
            put(f, d->A[v][k]);
        }
        fputc(']', f);
    }
#undef FIELD
    fprintf(f, "\n  }");
}

int main(int argc, char **argv)
{
    const char *ao = NULL, *vec = NULL, *rdm = NULL, *ref = NULL, *refvec = NULL,
               *prefix = "acpair_out", *r1opt = "peak";
    double rmax = 6.0;
    int nr = 121, nth = 181, nth2 = 91, radial = 0, digits = 10;
    core_list cl = {0};
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
#define NEXT() (i + 1 < argc ? argv[++i] : (die("a value is missing after", a), ""))
        if (!strcmp(a, "--ao")) ao = NEXT();
        else if (!strcmp(a, "--vec")) vec = NEXT();
        else if (!strcmp(a, "--rdm2")) rdm = NEXT();
        else if (!strcmp(a, "--ref")) ref = NEXT();
        else if (!strcmp(a, "--ref-vec")) refvec = NEXT();
        else if (!strcmp(a, "--r1")) r1opt = NEXT();
        else if (!strcmp(a, "--rmax")) rmax = atof(NEXT());
        else if (!strcmp(a, "--nr")) nr = atoi(NEXT());
        else if (!strcmp(a, "--ntheta")) nth = atoi(NEXT());
        else if (!strcmp(a, "--ntheta2")) nth2 = atoi(NEXT());
        else if (!strcmp(a, "--radial")) radial = 1;
        else if (!strcmp(a, "--digits")) digits = atoi(NEXT());
        else if (!strcmp(a, "-o")) prefix = NEXT();
        else if (!strcmp(a, "--core")) {
            if (i + 1 >= argc || argv[i + 1][0] == '-')
                die("values are missing after", a);
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                const char *s = argv[++i];
                const char *q = strchr(LETTERS, s[0] >= 'a' && s[0] <= 'z' ? s[0] - 32 : s[0]);
                if (!strcmp(s, "none")) {
                    cl.mode = 2;
                    continue;
                }
                int ok = s[0] && q && q - LETTERS < AC_BASIS_MAXL && s[1] == ':';
                const char *t = s + 1;
                while (ok && *t) {
                    char *end;
                    long c = strtol(t + 1, &end, 10);
                    ok = end != t + 1 && (!*end || *end == ',') && c >= 1 && c <= 999 && cl.n < 200;
                    if (ok) {
                        cl.l[cl.n] = (int)(q - LETTERS);
                        cl.i[cl.n++] = (int)c;
                    }
                    t = end;
                }
                if (!ok)
                    die("--core takes orbitals numbered within l, e.g. S:1,2 P:1, or none, not", s);
                cl.mode = 1;
            }
        } else if (!strcmp(a, "-h") || !strcmp(a, "--help")) {
            puts("usage: acpair --ao fort.18 --vec fort.21 --rdm2 atom.2RDM\n"
                 "              [--ref FILE [--ref-vec fort.21]] [--core S:1,2 P:1 ... | none]\n"
                 "              [--r1 R|peak|mean] [--rmax R] [--nr N] [--ntheta N] [--ntheta2 N]\n"
                 "              [--radial] [--digits D] [-o PREFIX]\nSee docs/PAIR_DENSITY.md.");
            return 0;
        } else
            die("unknown option", a);
#undef NEXT
    }
    if (!ao || !vec || !rdm)
        die("--ao, --vec and --rdm2 are needed (acpair --help)", NULL);
    if (refvec && !ref)
        die("--ref-vec without --ref", NULL);
    if (!(rmax > 0.0) || nr < 2 || nth < 2 || nth2 < 2 || digits < 1 || digits > 17)
        die("--rmax > 0, --nr, --ntheta, --ntheta2 of at least 2 and --digits 1 to 17", NULL);

    dens s[2];
    int ns = ref ? 2 : 1;
    load(&s[0], rdm, ao, vec, &cl);
    if (ref) {
        load(&s[1], ref, ao, refvec ? refvec : vec, &cl);
        if (s[0].ncore != s[1].ncore)
            die("--rdm2 and --ref have different closed shells; give them with --core", NULL);
        if (s[0].nel != s[1].nel)
            die("--rdm2 and --ref have different numbers of electrons", NULL);
    }
    const int have_core = s[0].ncore > 0, nv = have_core ? 2 : 1;
    int bad = 0;
    for (int x = 0; x < ns; x++) {
        dens *d = &s[x];
        double dp = d->A[0][0] - d->nel * (d->nel - 1) / 2, de = d->eq - d->eee;
        printf("%s: pairs - N(N-1)/2 = %.1e, E_ee from the orbitals - CI = %.1e, <cos> = %.8f", d->path,
               dp, de, d->A[0][1] / d->A[0][0]);
        if (have_core) {
            printf(" (valence %.8f; core", d->A[1][1] / d->A[1][0]);
            for (int a = 0; a < d->nmo; a++)
                if (d->core[a])
                    printf(" %c:%d", LETTERS[d->lmo[a]], a - d->first[d->lmo[a]] + 1);
            printf(")");
        }
        printf("\n");
        /* E_ee: the R^k of ATOMCI are good to about 1e-8 each (acrad) */
        if (fabs(dp) > 1e-8 || fabs(de) > 1e-6 || d->orth > 1e-8) {
            fprintf(stderr, "acpair: %s does not belong to these orbitals\n", d->path);
            bad = 1;
        }
    }
    if (bad)
        return 1;

    static const char *const VN[2] = {"total", "valence"};
    double P[KMAX + 1];

    /* the angle, both radii integrated */
    FILE *f = create(prefix, "_angular.tsv");
    int v0 = nv - 1; /* the multipoles written: of the valence with --core */
    fprintf(f, "# generator: acpair\n# density: %s  ref: %s\n"
               "# P_*(theta): number of pairs per d(cos theta)/2; P_sin = P sin(theta)/2, per radian\n"
               "# dP: density - ref; P_k<k>: the term (2k+1) A_k P_k(cos theta), %s pairs\n",
            rdm, ref ? ref : "none", VN[v0]);
    fprintf(f, "theta_deg\tcos_theta");
    for (int v = 0; v < nv; v++)
        fprintf(f, "\tP_cos_%s\tP_sin_%s", VN[v], VN[v]);
    for (int v = 0; v < nv && ref; v++)
        fprintf(f, "\tdP_cos_%s\tdP_sin_%s", VN[v], VN[v]);
    for (int k = 0; k <= s[0].kmax; k++)
        fprintf(f, "\t%sP_k%d", ref ? "d" : "", k);
    fputc('\n', f);
    for (int it = 0; it < nth; it++) {
        double th = PI * it / (nth - 1), x = cos(th), p[2][2] = {{0}};
        legendre(x, P);
        for (int j = 0; j < ns; j++)
            for (int v = 0; v < nv; v++)
                for (int k = 0; k <= s[j].kmax; k++)
                    p[j][v] += (2 * k + 1) * s[j].A[v][k] * P[k];
        fprintf(f, "%.6f\t%.*e", 180.0 * it / (nth - 1), digits, x);
        for (int v = 0; v < nv; v++)
            fprintf(f, "\t%.*e\t%.*e", digits, p[0][v], digits, p[0][v] * sin(th) / 2);
        for (int v = 0; v < nv && ref; v++)
            fprintf(f, "\t%.*e\t%.*e", digits, p[0][v] - p[1][v], digits,
                    (p[0][v] - p[1][v]) * sin(th) / 2);
        for (int k = 0; k <= s[0].kmax; k++)
            fprintf(f, "\t%.*e", digits,
                    (2 * k + 1) * (s[0].A[v0][k] - (ref ? s[1].A[v0][k] : 0.0)) * P[k]);
        fputc('\n', f);
    }
    fclose(f);

    /* r1: the peak or the mean of the (valence) density of ref, or of rdm2 */
    double *R[2], *D1[2], *W[2][2];
    size_t maxp = 1;
    for (int j = 0; j < ns; j++) {
        R[j] = need(malloc((size_t)(s[j].nmo + 1) * sizeof(double)));
        D1[j] = need(malloc((size_t)(s[j].np + 1) * sizeof(double)));
        if ((size_t)s[j].np > maxp)
            maxp = (size_t)s[j].np;
        for (int v = 0; v < 2; v++)
            W[j][v] = need(malloc(((size_t)(KMAX + 1) * s[j].np + 1) * sizeof(double)));
    }
    double r1 = 0.0, q[2];
    const int jr = ns - 1;
    if (!strcmp(r1opt, "peak") || !strcmp(r1opt, "mean")) {
        double best = -1.0, s0 = 0.0, s1 = 0.0;
        const double dr = 0.001;
        for (int i = 1; i <= 40000; i++) {
            pair_values(&s[jr], i * dr, R[jr], D1[jr]);
            rho1(&s[jr], D1[jr], q);
            double y = q[nv - 1];
            if (y > best) {
                best = y;
                r1 = i * dr;
            }
            s0 += y;
            s1 += y * i * dr;
        }
        if (r1opt[0] == 'm')
            r1 = s1 / s0;
    } else {
        char *end;
        r1 = strtod(r1opt, &end);
        if (*end || !(r1 > 0.0))
            die("--r1 is a radius in bohr, peak or mean, not", r1opt);
    }

    /* the other electrons when one is at r1 */
    double n1[2][2];
    for (int j = 0; j < ns; j++) {
        pair_values(&s[j], r1, R[j], D1[j]);
        rho1(&s[j], D1[j], n1[j]);
        condition(&s[j], D1[j], W[j]);
    }
    f = create(prefix, "_2d_hole.tsv");
    fprintf(f, "# generator: acpair\n# density: %s  ref: %s\n# r1: %.8f bohr  pairs: %s\n", rdm,
            ref ? ref : "none", r1, VN[v0]);
    fprintf(f, "# rho2_cond = 2 rho2(r1,r2,theta) / rho1(r1): the other electrons with one at r1\n"
               "#   (volume element dr2 sin(theta)/2 dtheta, integral N-1)\n");
    if (ref)
        fprintf(f, "# drho2_cond = 2 (rho2 - rho2_ref) / rho1_ref(r1)\n"
                   "# dcond = rho2_cond - rho2_cond_ref (integral 0)\n");
    fprintf(f, "# a blank line after each r2 (gnuplot: splot ... with pm3d)\n");
    fprintf(f, "r2_bohr\ttheta_deg\trho2_cond%s\n", ref ? "\tdrho2_cond\tdcond" : "");
    double *D = need(malloc(maxp * sizeof *D));
    for (int i = 0; i < nr; i++) {
        double r2 = rmax * i / (nr - 1), B[2][KMAX + 1] = {{0}};
        for (int j = 0; j < ns; j++) {
            pair_values(&s[j], r2, R[j], D);
            for (int k = 0; k <= s[j].kmax; k++) {
                const double *w = W[j][v0] + (size_t)k * s[j].np;
                for (int p = 0; p < s[j].np; p++)
                    B[j][k] += w[p] * D[p];
            }
        }
        for (int it = 0; it < nth2; it++) {
            double c[2] = {0.0, 0.0};
            legendre(cos(PI * it / (nth2 - 1)), P);
            for (int j = 0; j < ns; j++)
                for (int k = 0; k <= s[j].kmax; k++)
                    c[j] += 2.0 * (2 * k + 1) * B[j][k] * P[k];
            fprintf(f, "%.6f\t%.4f\t%.*e", r2, 180.0 * it / (nth2 - 1), digits, c[0] / n1[0][v0]);
            if (ref)
                fprintf(f, "\t%.*e\t%.*e", digits, (c[0] - c[1]) / n1[1][v0], digits,
                        c[0] / n1[0][v0] - c[1] / n1[1][v0]);
            fputc('\n', f);
        }
        fputc('\n', f);
    }
    fclose(f);

    /* the two radii, the angle integrated */
    if (radial) {
        f = create(prefix, "_radial.tsv");
        fprintf(f, "# generator: acpair\n# density: %s  ref: %s\n# G(r1,r2) = the k = 0 part of rho2;"
                   " integral over both radii = number of %s pairs\n",
                rdm, ref ? ref : "none", VN[v0]);
        fprintf(f, "r1_bohr\tr2_bohr\tG%s\n", ref ? "\tdG" : "");
        double *T[2] = {NULL, NULL};
        for (int j = 0; j < ns; j++) {
            T[j] = need(malloc((size_t)nr * (s[j].np + 1) * sizeof(double)));
            for (int i = 0; i < nr; i++)
                pair_values(&s[j], rmax * i / (nr - 1), R[j], T[j] + (size_t)i * s[j].np);
        }
        for (int i = 0; i < nr; i++) {
            for (int j = 0; j < ns; j++)
                condition(&s[j], T[j] + (size_t)i * s[j].np, W[j]);
            for (int m = 0; m < nr; m++) {
                double g[2] = {0.0, 0.0};
                for (int j = 0; j < ns; j++)
                    for (int p = 0; p < s[j].np; p++)
                        g[j] += W[j][v0][p] * T[j][(size_t)m * s[j].np + p];
                fprintf(f, "%.6f\t%.6f\t%.*e", rmax * i / (nr - 1), rmax * m / (nr - 1), digits, g[0]);
                if (ref)
                    fprintf(f, "\t%.*e", digits, g[0] - g[1]);
                fputc('\n', f);
            }
            fputc('\n', f);
        }
        fclose(f);
        free(T[0]);
        free(T[1]);
    }

    f = create(prefix, "_pair_summary.json");
    fprintf(f, "{\n  \"generator\": \"acpair\",\n  \"spin\": \"sum\",\n  \"r1_bohr\": ");
    put(f, r1);
    fprintf(f, ",\n");
    summary(f, "density", &s[0], have_core);
    if (ref) {
        fprintf(f, ",\n");
        summary(f, "ref", &s[1], have_core);
        for (int v = 0; v < nv; v++) {
            double a = s[0].A[v][1] / s[0].A[v][0], b = s[1].A[v][1] / s[1].A[v][0];
            fprintf(f, ",\n  \"delta_cos_theta12_%s\": ", VN[v]);
            put(f, a - b);
            fprintf(f, ",\n  \"delta_pairs_%s\": ", VN[v]);
            put(f, s[0].A[v][0] - s[1].A[v][0]);
        }
    }
    fprintf(f, "\n}\n");
    fclose(f);
    for (int j = 0; j < ns; j++) {
        free(R[j]);
        free(D1[j]);
        free(W[j][0]);
        free(W[j][1]);
        free(s[j].lmo);
        free(s[j].core);
        free(s[j].gam);
        free(s[j].pid);
        free(s[j].pa);
        free(s[j].pb);
        free(s[j].S);
        free(s[j].r);
        ac_basis_free(&s[j].b);
    }
    free(D);
    return 0;
}
