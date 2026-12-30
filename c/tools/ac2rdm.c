/*
 * ac2rdm.c -- the spin-summed two-particle density of a CI state, in the
 * multipole form of the energy expression, as a text file.
 *
 *   ac2rdm CFPTBL fort.15 fort.16 [--root N | --csf N | --csf main]
 *          [--thr X] [--dense N] [-o FILE]
 *
 * fort.15 is the energy expression (NFTE) and fort.16 the integrals (NFTRI)
 * of an ATOMCI run. H is built from the two and solved (LAPACK up to
 * 1500 CSFs or --dense, Davidson above), and
 *   Gamma(address) = sum_IJ c_I c_J (coefficient of that integral in H_IJ),
 * so that E_ee = sum Gamma^k(ij;pq) R^k(ij;pq), i and p on electron 1.
 * The coefficients do not depend on the radial functions, so the same Gamma
 * gives the pair density (docs/PAIR_DENSITY.md). --csf takes a single CSF in
 * place of the CI vector: the Hartree-Fock density, when that CSF is the HF
 * configuration and the orbitals are the HF orbitals ("main": the CSF of the
 * largest weight in the root).
 *
 * Checked on every run (exit status 1 on failure): E1 + E_ee = E, the number
 * of pairs, and the partial trace against the one-particle density.
 */
#include "ac_cfp.h"
#include "ac_ci.h"
#include "ac_ftnio.h"
#include "ac_ints.h"
#include "ac_tape.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void die(const char *msg, const char *arg)
{
    fprintf(stderr, "ac2rdm: %s%s%s\n", msg, arg ? " " : "", arg ? arg : "");
    exit(2);
}

static void *need(void *p)
{
    if (!p) {
        fprintf(stderr, "ac2rdm: out of memory\n");
        exit(1);
    }
    return p;
}

/* H, lower index first: row lo, columns hi >= lo ascending */
typedef struct {
    int n;
    size_t *at; /* [n + 1] */
    int *col;
    double *v;
} sym;

static void sym_mul(void *ctx, int m, const double *V, double *AV)
{
    const sym *H = ctx;
    size_t n = (size_t)H->n;
    memset(AV, 0, n * (size_t)m * sizeof *AV);
    for (int k = 0; k < m; k++) {
        const double *x = V + n * (size_t)k;
        double *y = AV + n * (size_t)k;
        for (int i = 0; i < H->n; i++)
            for (size_t e = H->at[i]; e < H->at[i + 1]; e++) {
                int j = H->col[e];
                y[i] += H->v[e] * x[j];
                if (j != i)
                    y[j] += H->v[e] * x[i];
            }
    }
}

static double sym_elem(void *ctx, int a, int b)
{
    const sym *H = ctx;
    int i = a < b ? a : b, j = a < b ? b : a;
    size_t lo = H->at[i], hi = H->at[i + 1];
    while (lo < hi) {
        size_t mid = (lo + hi) / 2;
        if (H->col[mid] < j)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo < H->at[i + 1] && H->col[lo] == j ? H->v[lo] : 0.0;
}

typedef struct {
    int col;
    double v;
} ent;

static int by_col(const void *a, const void *b)
{
    int x = ((const ent *)a)->col, y = ((const ent *)b)->col;
    return (x > y) - (x < y);
}

/* the data records of the tape; f returns after the header */
static void tape_open(ac_ftn_file *f, ac_nfte_head *h, const char *path)
{
    char err[256] = "cannot open";
    if (ac_ftn_open(f, path, "rb") || ac_nfte_read_head(f, h, err, sizeof err)) {
        fprintf(stderr, "ac2rdm: %s: %s\n", path, err);
        exit(1);
    }
}

#define PAIR_OF(r, p, lo, hi)                                                                   \
    int lo = (r).indexi[p] - 1, hi = ((r).nii ? (r).indexj[p] : (r).indexi[p]) - 1;             \
    if (lo > hi) {                                                                              \
        int t_ = lo;                                                                            \
        lo = hi;                                                                                \
        hi = t_;                                                                                \
    }

static void build_h(sym *H, int n, const char *path, const ac_ints *ints)
{
    ac_ftn_file f;
    ac_nfte_head h;
    ac_nfte_rec r;
    memset(&r, 0, sizeof r);
    H->n = n;
    H->at = need(calloc((size_t)n + 2, sizeof *H->at));
    /* pass 0 counts the entries of each row, pass 1 stores them */
    ent *e = NULL;
    size_t *fill = need(calloc((size_t)n + 1, sizeof *fill));
    for (int pass = 0; pass < 2; pass++) {
        int st;
        tape_open(&f, &h, path);
        while ((st = ac_nfte_read_rec(&f, &r)) == AC_FTN_OK)
            for (int p = 0; r.noe && p < r.nij; p++) {
                PAIR_OF(r, p, lo, hi)
                if (lo < 0 || hi >= n)
                    die("a CSF number out of range on", path);
                if (!pass) {
                    fill[lo]++;
                    continue;
                }
                double v = 0.0;
                for (int k = 0; k < r.noe; k++) {
                    int at = r.isqn[p * r.noe + k];
                    if (at < 1 || at > ints->n)
                        die("an integral address out of range on", path);
                    v += r.wt[k] * ints->x[at];
                }
                e[fill[lo]++] = (ent){hi, v};
            }
        if (st != AC_FTN_EOF)
            die("cannot read a record of", path);
        ac_ftn_close(&f);
        ac_nfte_head_free(&h);
        if (!pass) {
            size_t s = 0;
            for (int i = 0; i < n; i++) {
                size_t c = fill[i];
                H->at[i] = fill[i] = s;
                s += c;
            }
            H->at[n] = s;
            e = need(malloc((s + 1) * sizeof *e));
        }
    }
    ac_nfte_rec_free(&r);
    /* sort each row, add up entries of the same pair */
    size_t out = 0, tot = H->at[n];
    H->col = need(malloc((tot + 1) * sizeof *H->col));
    H->v = need(malloc((tot + 1) * sizeof *H->v));
    for (int i = 0; i < n; i++) {
        size_t a = H->at[i], b = H->at[i + 1], start = out;
        qsort(e + a, b - a, sizeof *e, by_col);
        for (size_t k = a; k < b; k++) {
            if (out > start && H->col[out - 1] == e[k].col)
                H->v[out - 1] += e[k].v;
            else {
                H->col[out] = e[k].col;
                H->v[out++] = e[k].v;
            }
        }
        H->at[i] = start;
    }
    H->at[n] = out;
    free(e);
    free(fill);
}

int main(int argc, char **argv)
{
    const char *pos[3] = {0}, *out = "atom.2RDM", *csf = NULL;
    int np = 0, root = 1, dense = 1500;
    double thr = 1e-12;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
#define NEXT() (i + 1 < argc ? argv[++i] : (die("a value is missing after", a), ""))
        if (!strcmp(a, "--root")) root = atoi(NEXT());
        else if (!strcmp(a, "--csf")) csf = NEXT();
        else if (!strcmp(a, "--thr")) thr = atof(NEXT());
        else if (!strcmp(a, "--dense")) dense = atoi(NEXT());
        else if (!strcmp(a, "-o")) out = NEXT();
        else if (a[0] == '-') die("unknown option", a);
        else if (np < 3) pos[np++] = a;
        else die("too many arguments:", a);
#undef NEXT
    }
    if (np < 3) {
        fprintf(stderr, "usage: ac2rdm CFPTBL fort.15 fort.16 [--root N | --csf N | --csf main]"
                        " [--thr X] [--dense N] [-o FILE]\nSee docs/PAIR_DENSITY.md.\n");
        return 2;
    }

    char err[256];
    ac_cfptab t;
    ac_ints ints;
    ac_nfte_head h;
    ac_ftn_file f;
    ac_ci ci;
    if (ac_cfp_load(&t, pos[0], err, sizeof err) || ac_ints_load(&ints, pos[2], err, sizeof err)) {
        fprintf(stderr, "ac2rdm: %s\n", err);
        return 1;
    }
    tape_open(&f, &h, pos[1]);
    ac_ftn_close(&f);
    if (ac_ci_from_nfte(&ci, &t, &ints, &h, err, sizeof err)) {
        fprintf(stderr, "ac2rdm: %s and %s: %s\n", pos[1], pos[2], err);
        return 1;
    }
    int n = ci.ncsf, nw = ci.nwt;
    if (root < 1 || root > n)
        die("--root is outside the CI space", NULL);

    sym H;
    build_h(&H, n, pos[1], &ints);
    double *c = need(calloc((size_t)n, sizeof *c)), E = 0.0;
    int one = csf && strcmp(csf, "main") ? atoi(csf) : 0;
    if (csf && strcmp(csf, "main") && (one < 1 || one > n))
        die("--csf is a CSF number or main, not", csf);
    if (!one) {
        int nr = root < n ? root + 1 : root; /* one more, to see a degenerate root */
        double *w = need(malloc((size_t)n * sizeof *w));
        if (n <= dense) {
            double *D = need(calloc((size_t)n * n, sizeof *D));
            for (int i = 0; i < n; i++)
                for (size_t e = H.at[i]; e < H.at[i + 1]; e++)
                    D[(size_t)i * n + H.col[e]] = D[(size_t)H.col[e] * n + i] = H.v[e];
            if (ac_ci_eigvecs(n, D, w))
                die("dsyev failed", NULL);
            memcpy(c, D + (size_t)(root - 1) * n, (size_t)n * sizeof *c);
            free(D);
        } else {
            double *x = need(malloc((size_t)n * nr * sizeof *x));
            int it;
            if (ac_ci_davidson_op(n, sym_mul, sym_elem, &H, nr, 1e-9, w, x, &it))
                die("the Davidson iteration did not converge", NULL);
            memcpy(c, x + (size_t)(root - 1) * n, (size_t)n * sizeof *c);
            free(x);
        }
        E = w[root - 1];
        if ((root < n && w[root] - E < 1e-8) || (root > 1 && E - w[root - 2] < 1e-8))
            fprintf(stderr, "ac2rdm: warning: root %d is degenerate; its density is not unique\n",
                    root);
        free(w);
    }
    int main_csf = 0;
    for (int i = 1; i < n; i++)
        if (fabs(c[i]) > fabs(c[main_csf]))
            main_csf = i;
    double wmain = c[main_csf] * c[main_csf];
    if (csf) {
        if (!one)
            one = main_csf + 1;
        memset(c, 0, (size_t)n * sizeof *c);
        c[one - 1] = 1.0;
        E = sym_elem(&H, one - 1, one - 1);
    }

    /* Gamma, one number per integral address */
    double *G = need(calloc((size_t)ints.n + 1, sizeof *G));
    ac_nfte_head h2;
    ac_nfte_rec r;
    memset(&r, 0, sizeof r);
    tape_open(&f, &h2, pos[1]);
    while (ac_nfte_read_rec(&f, &r) == AC_FTN_OK)
        for (int p = 0; r.noe && p < r.nij; p++) {
            PAIR_OF(r, p, lo, hi)
            double w = (lo == hi ? 1.0 : 2.0) * c[lo] * c[hi];
            if (w != 0.0)
                for (int k = 0; k < r.noe; k++)
                    G[r.isqn[p * r.noe + k]] += w * r.wt[k];
        }
    ac_ftn_close(&f);
    ac_nfte_head_free(&h2);
    ac_nfte_rec_free(&r);

    double e1 = 0.0, e2 = 0.0, nel = 0.0;
    for (long i = 1; i <= ints.n; i++)
        *(i <= ints.n1 ? &e1 : &e2) += G[i] * ints.x[i];
    for (int a = 1; a <= nw; a++)
        nel += G[ac_addr_one(&ci.addr, a, a)];

    /* the partial trace of k = 0 is (N - 1) gamma_ab */
    double pairs = 0.0, dpart = 0.0;
    for (int a = 1; a <= nw; a++)
        for (int b = a; b <= nw; b++) {
            if (ci.lorb[a] != ci.lorb[b])
                continue;
            double s = 0.0;
            for (int d = 1; d <= nw; d++) {
                double v = G[ac_addr_two(&ci.addr, 1, a, b, d, d)];
                s += a == b && d == a ? 2 * v : v;
                if (a == b && d >= a)
                    pairs += v;
            }
            dpart = fmax(dpart, fabs(s - (nel - 1) * G[ac_addr_one(&ci.addr, a, b)]));
        }
    double de = e1 + e2 - E, dp = pairs - nel * (nel - 1) / 2;
    int bad = !(fabs(de) < 1e-9 * fmax(1.0, fabs(E)) && fabs(dp) < 1e-9 && dpart < 1e-9 &&
                fabs(nel - nearbyint(nel)) < 1e-9);

    /* orbitals by (l, index within l): seq[l][i] */
    int nl = 0, nob[AC_ADDR_MAXL + 1] = {0};
    int *seq = need(calloc((size_t)(AC_ADDR_MAXL + 1) * (nw + 1), sizeof *seq));
    for (int a = 1; a <= nw; a++) {
        int l = ci.lorb[a], i = ci.addr.nwsq[a];
        if (i < 1 || i > nw)
            die("an orbital index out of range on", pos[1]);
        seq[l * (nw + 1) + i] = a;
        if (l + 1 > nl) nl = l + 1;
        if (i > nob[l]) nob[l] = i;
    }
    int *ord = need(malloc((size_t)nw * sizeof *ord)), no = 0;
    for (int l = 0; l < nl; l++)
        for (int i = 1; i <= nob[l]; i++)
            if (seq[l * (nw + 1) + i])
                ord[no++] = seq[l * (nw + 1) + i];
    int32_t *nwth = need(malloc((size_t)nw * sizeof *nwth));
    ac_nfte_nwth(&t, &h, nwth);

    FILE *o = fopen(out, "w");
    if (!o)
        die("cannot write", out);
    char title[121];
    memcpy(title, h.name, 120);
    title[120] = 0;
    for (int i = 0; i < 120; i++)
        if (title[i] < 32 || title[i] > 126)
            title[i] = ' ';
    for (int i = 119; i >= 0 && title[i] == ' '; i--)
        title[i] = 0;
    long nnz = 0;
    double dropped = 0.0;
    for (long i = ints.n1 + 1; i <= ints.n; i++) {
        nnz += fabs(G[i]) >= thr && G[i] != 0.0;
        dropped += fabs(G[i]) < thr ? fabs(G[i]) : 0.0;
    }
    fprintf(o, "# ATOMCI2_2RDM  VERSION 1.0\n# TITLE: %s\n", title);
    fprintf(o, "# NELEC: %.0f  MULT: %d  2L+1: %d  NCSF: %d\n", nel, h.ispin, h.iorb, n);
    if (csf)
        fprintf(o, "# STATE: CSF %d\n", one);
    else
        fprintf(o, "# STATE: ROOT %d  MAIN_CSF: %d  WEIGHT: %.8f\n", root, main_csf + 1, wmain);
    fprintf(o, "# ENERGY_TOT: %.12f  ENERGY_1E: %.12f  ENERGY_EE: %.12f\n", E, e1, e2);
    fprintf(o, "# ORB_SOURCE: NFTRC2  NSYM: %d  NOB:", nl);
    for (int l = 0; l < nl; l++)
        fprintf(o, " %d", nob[l]);
    fprintf(o, "\n# CLOSED_SHELLS:");
    for (int i = 0; i < nw; i++)
        if (nwth[ord[i] - 1] % 256)
            fprintf(o, " %d,%d", ci.lorb[ord[i]], ci.addr.nwsq[ord[i]]);
    fprintf(o, "   (l,index; closed in every CSF)\n");
    fprintf(o, "# SPIN: SUM\n");
    fprintf(o, "# STORAGE_MODE: CANONICAL_UNIQUE   (one row per R^k, equivalent orders folded in:"
               " sum gamma_k R^k = ENERGY_EE)\n");
    fprintf(o, "# CANONICAL_SYM: (li,i) <= (lp,p), (lj,j) <= (lq,q), (i,p) <= (j,q);"
               " i and p on electron 1, j and q on electron 2\n");
    fprintf(o, "# THR2RDM: %.6e  NNZ: %ld\n", thr, nnz);
    fprintf(o, "# COLUMNS: li i  lj j  lp p  lq q  k  gamma_k\n");
    /* every address once: mark it when written */
    long wrote = 0;
    char *done = need(calloc((size_t)ints.n + 1, 1));
    for (int ia = 0; ia < no; ia++)
        for (int ib = ia; ib < no; ib++)
            for (int ic = ia; ic < no; ic++)
                for (int id = ic == ia ? ib : ic; id < no; id++) {
                    int a = ord[ia], b = ord[ib], x = ord[ic], y = ord[id];
                    int la = ci.lorb[a], lb = ci.lorb[b], lx = ci.lorb[x], ly = ci.lorb[y];
                    if ((la + lb + lx + ly) % 2)
                        continue;
                    int k0 = lb - la > ly - lx ? lb - la : ly - lx;
                    int k1 = la + lb < lx + ly ? la + lb : lx + ly;
                    if ((la + lb + k0) % 2)
                        k0++;
                    for (int k = k0; k <= k1; k += 2) {
                        int at = ac_addr_two(&ci.addr, 2 * k + 1, a, b, x, y);
                        if (done[at] || fabs(G[at]) < thr || G[at] == 0.0)
                            continue;
                        done[at] = 1;
                        wrote++;
                        fprintf(o, "%2d %3d %2d %3d %2d %3d %2d %3d %2d %+.16e\n", la,
                                ci.addr.nwsq[a], lx, ci.addr.nwsq[x], lb, ci.addr.nwsq[b], ly,
                                ci.addr.nwsq[y], k, G[at]);
                    }
                }
    if (fclose(o))
        die("cannot write", out);
    printf("ac2rdm: %d CSFs, %d orbitals, %.0f electrons\n", n, nw, nel);
    if (csf)
        printf("CSF %d: E = %.12f, E_ee = %.12f\n", one, E, e2);
    else
        printf("root %d: E = %.12f, E_ee = %.12f, CSF %d has weight %.6f\n", root, E, e2,
               main_csf + 1, wmain);
    printf("E1 + E_ee - E = %.1e, pairs - N(N-1)/2 = %.1e, partial trace - (N-1) gamma %.1e\n", de,
           dp, dpart);
    printf("%s: %ld elements, %.1e in the sum of those below %.0e\n", out, wrote, dropped, thr);
    if (wrote != nnz) {
        fprintf(stderr, "ac2rdm: %ld elements, %ld written\n", nnz, wrote);
        bad = 1;
    }
    if (bad)
        fprintf(stderr, "ac2rdm: a sum rule failed\n");
    free(done);
    free(nwth);
    free(ord);
    free(seq);
    free(G);
    free(c);
    free(H.at);
    free(H.col);
    free(H.v);
    ac_ci_free(&ci);
    ac_nfte_head_free(&h);
    ac_ints_free(&ints);
    ac_cfp_free(&t);
    return bad;
}
