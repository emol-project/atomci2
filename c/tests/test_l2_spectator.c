/*
 * test_l2_spectator.c -- L2: shells before the first operator whose states
 * differ between bra and ket. The matrix element must vanish.
 *
 * usage: test_l2_spectator CFPTBL
 *
 * SMAT never asks for such an element (a shell whose state alone differs
 * always carries an operator), so the recorded calls of test_l2_shms.c do
 * not contain one. The Fortran SHMS is called here in the same process, on
 * pairs that have the same electron numbers and couplings everywhere:
 *
 *   1. d3 2D (two states, seniority 1 and 3), then one electron p -> p'
 *   2. p1 p2(3P or 1D) coupled to 2D, then one electron p -> p'
 *
 * Both the Fortran W and ac_factor_shms are compared with the known answer:
 * 0 when the states differ, the same nonzero value when they agree. Until
 * 2026-12-11 the Fortran FACTOR (src/wt9x.fpl) compared the bra state with
 * itself and returned the nonzero value in every case.
 */
#include "ac_cfp.h"
#include "ac_factor.h"
#include "ftn_decl.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define TOL 1e-12
#define CSL(ts, tL) (256 * ((ts) + 1) + (tL) + 1) /* coupling code, 2S and 2L */

void tshms_(const int32_t *itest);
void shms_(int32_t *nhlf, int32_t *nhst, int32_t *nhwn, int32_t *nhwq, int32_t *nhwcsl,
           int32_t *nhvn, int32_t *nhvq, int32_t *nhvcsl, const int32_t *itest,
           const int32_t *c1, const int32_t *a1, const int32_t *lsi, const int32_t *lri,
           const int32_t *c2, const int32_t *a2, const int32_t *lsf, const int32_t *lrf,
           const int32_t *lst, const int32_t *lrt, const int32_t *nht, double *w);

typedef struct {
    int32_t code[12], nel[12], csl[12];
} side;

/* SHMS goes to SHMSD only for operators that are not scalar in total, or after
   TSHMSB(1); neither happens here, so SHMSD and what it needs are not linked. */
void shmsd_(void)
{
    fprintf(stderr, "SHMSD was called\n");
    exit(2);
}

static ac_cfptab t;
static int nbad, ncase;

/* the codes of the states (2S, 2L) of l^n; returns how many there are */
static int states(int l, int n, int ts, int tL, int32_t out[4])
{
    const int *c;
    int k = ac_cfp_states(&t, l, n, &c), m = 0;
    for (int i = 0; i < k; i++) {
        ac_shell_qn q;
        if (!ac_cfp_decode(&t, c[i], &q) && q.ts == ts && q.tL == tL && m < 4)
            out[m++] = (int32_t)c[i];
    }
    return m;
}

/* the scalar one-electron operator c1 <- a1; lf: 2l+1 of the shells */
static void run(const char *name, int nht, const int32_t *lf, const side *bra,
                const side *ket, int c1, int a1, double want)
{
    int32_t nhlf[12] = {0}, nhst[12] = {0};
    side b = *bra, k = *ket;
    for (int i = 0; i < nht; i++) {
        nhlf[i] = lf[i];
        nhst[i] = i + 1;
    }
    nhlf[nht] = 1; /* the empty shell nht+1 stands for "no second operator" */
    const int32_t zero = 0, one = 1, n = nht, n1 = nht + 1, ic = c1, ia = a1;
    double w = 0.0;
    shms_(nhlf, nhst, b.code, b.nel, b.csl, k.code, k.nel, k.csl, &zero, &ic, &ia, &one,
          &one, &n1, &n1, &one, &one, &one, &one, &n, &w);
    int err;
    double v = ac_factor_shms(&t, nht, nhlf, b.code, b.nel, b.csl, k.code, k.nel, k.csl, c1,
                              a1, 1, 1, n1, n1, 1, 1, 1, 1, 1, &err);
    int ok = !err && fabs(w - want) <= TOL && fabs(v - want) <= TOL;
    printf("%-34s expected %9.6f  Fortran %9.6f  C %9.6f  %s\n", name, want, w, v,
           ok ? "ok" : "WRONG");
    nbad += !ok;
    ncase++;
}

int main(int argc, char **argv)
{
    char err[256], name[64];
    if (argc != 2) {
        fprintf(stderr, "usage: %s CFPTBL\n", argv[0]);
        return 2;
    }
    if (ac_cfp_load(&t, argv[1], err, sizeof err)) {
        fprintf(stderr, "ac_cfp_load: %s\n", err);
        return 2;
    }
    const int32_t zero = 0;
    ftnload_(argv[1], strlen(argv[1]));
    tshms_(&zero);

    int32_t d[4], p0[4], p1[4], x[4], st[2];
    if (states(2, 3, 1, 4, d) != 2 || states(1, 0, 0, 0, p0) != 1 ||
        states(1, 1, 1, 2, p1) != 1) {
        fprintf(stderr, "unexpected shell states\n");
        return 2;
    }
    /* <p| c+ a~ |p'>, scalar: the same for every case, -1/sqrt(6) */
    const double me = -1.0 / sqrt(6.0);

    const int32_t lf1[3] = {5, 3, 3};
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            side a = {{d[i], p1[0], p0[0]}, {3, 1, 0}, {CSL(1, 4), CSL(2, 2), CSL(2, 2)}};
            side b = {{d[j], p0[0], p1[0]}, {3, 0, 1}, {CSL(1, 4), CSL(1, 4), CSL(2, 2)}};
            snprintf(name, sizeof name, "d3 2D(%d) | d3 2D(%d), 2 <- 3", i + 1, j + 1);
            run(name, 3, lf1, &a, &b, 2, 3, i == j ? me : 0.0);
            snprintf(name, sizeof name, "d3 2D(%d) | d3 2D(%d), 3 <- 2", j + 1, i + 1);
            run(name, 3, lf1, &b, &a, 3, 2, i == j ? me : 0.0);
        }

    const char *nm[2] = {"3P", "1D"};
    if (states(1, 2, 2, 2, x) != 1)
        return 2;
    st[0] = x[0];
    if (states(1, 2, 0, 4, x) != 1)
        return 2;
    st[1] = x[0];
    const int32_t lf2[4] = {3, 3, 3, 3};
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            side a = {{p1[0], st[i], p1[0], p0[0]},
                      {1, 2, 1, 0},
                      {CSL(1, 2), CSL(1, 4), CSL(2, 2), CSL(2, 2)}};
            side b = {{p1[0], st[j], p0[0], p1[0]},
                      {1, 2, 0, 1},
                      {CSL(1, 2), CSL(1, 4), CSL(1, 4), CSL(2, 2)}};
            snprintf(name, sizeof name, "p p2(%s) 2D | p p2(%s) 2D, 3 <- 4", nm[i], nm[j]);
            run(name, 4, lf2, &a, &b, 3, 4, i == j ? me : 0.0);
        }

    printf("%d cases, %d wrong\nL2 (shells before the operators) %s\n", ncase, nbad,
           nbad ? "FAILED" : "passed");
    if (nbad)
        printf("(FTN_BUILD must be built from the src/ of this tree: "
               "tests/trace/build_trace.sh)\n");
    ac_cfp_free(&t);
    return nbad ? 1 : 0;
}
