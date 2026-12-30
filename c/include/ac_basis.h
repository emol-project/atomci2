/*
 * ac_basis.h -- the radial basis and the MO coefficients of an ATOMCI run
 * (stage 2, S2-M3).
 *
 * Basis: the header of the AO integral file NFAII (unit 18), written by
 * AIISTF (STO) or AIIGT4 (GTO):
 *   NAME(33), LMAX, NWT, I1, I1, LOEI, ISSH(LMAX), MPOB(NWT), MOB(NWT)  int32
 *   Z, Z0                                                              real*8
 *   NPQN(NWT) int32, DEL(NWT) real*8
 * and for GTO additionally
 *   IFST(LMAX), INXT(NWT), NTERM(NWT) int32, CE(40,150), OE(40,150) real*8
 * (DEL already squared there; CE still the coefficients of normalized
 * primitives, which AIIGT4 scales by OE^((2n+1)/4) only after writing).
 * Radial functions, normalized to integral R^2 r^2 dr = 1:
 *   STO  R(r) = N r^(n-1) exp(-DEL r)
 *   GTO  R(r) = N sum_j CE(j) r^(n-1) exp(-DEL OE(j) r^2)
 * Basis functions of one l are taken in the order the integral routines
 * use: contiguous by l for STO, the IFST/INXT chain for GTO.
 *
 * MO coefficients: the file written by WRTCP (unit NFTRC2 = 21 after TR):
 *   NCOD, LTRB, NSYM, NBF(20), NOB(20), NTAB(21)   then per l records
 *   NT, C(NT) holding NBF(l)*NOB(l) coefficients, basis index fastest.
 */
#ifndef AC_BASIS_H
#define AC_BASIS_H

#define AC_BASIS_MAXL 20
#define AC_BASIS_MAXPRIM 40

typedef struct {
    int l, n;                       /* orbital momentum, power r^(n-1)      */
    int gto;                        /* 0 STO, 1 GTO                          */
    int nprim;
    double alpha[AC_BASIS_MAXPRIM]; /* exponents of r (STO) or r^2 (GTO)     */
    double coef[AC_BASIS_MAXPRIM];  /* contraction coefficients, normalized  */
} ac_bfn;

typedef struct {
    double z;                      /* nuclear charge                         */
    int gto;
    int nbf;
    ac_bfn *bf;                    /* [nbf], grouped by l                    */
    int nl;                        /* number of l blocks (LMAX)              */
    int first[AC_BASIS_MAXL];      /* [l] index of the first function of l   */
    int count[AC_BASIS_MAXL];      /* [l] number of functions of l           */
    /* MO coefficients */
    int nob[AC_BASIS_MAXL];        /* [l] number of MOs                      */
    double *c[AC_BASIS_MAXL];      /* [l] count[l] x nob[l], basis fastest   */
} ac_basis;

/* The basis alone (NFAII); nob[l] = 0 and c[l] = NULL. Returns 0 or -1. */
int ac_basis_load_ao(ac_basis *b, const char *ao_path, char *err, int errlen);

/* After ac_basis_load_ao: the MO coefficients of WRTCP (unit 21). */
int ac_basis_load_vec(ac_basis *b, const char *vec_path, char *err, int errlen);

/* A vector file IVCS (unit 27, e.g. atom.NO), written by STOVC, WMEGU,
   RPAUL or RPAULC; FIND and PRINT of src/cinewx.f read it. A sequence of
   vector sets, each
     NAME(20) (80 characters), NSET, NSYM, NBF(20), NOB(20), ...  int32
   (the rest of the record, NIND and IND or five zeros, is not used), then
   for every l with NBF(l)*NOB(l) > 0 one record
     M int32, C(NBF(l)*NOB(l)) real*8, basis index fastest.
   M is l counted from 0 in the files seen; l+1 is accepted as well. */
typedef struct {
    int nset, nsym;
    int nbf[AC_BASIS_MAXL], nob[AC_BASIS_MAXL];
    char name[81]; /* NAME without the trailing blanks */
} ac_ivcs_info;

/* The headers of all sets, at most max of them. Returns the number of sets
   in the file (which may exceed max) or -1. */
int ac_ivcs_list(const char *ivcs_path, ac_ivcs_info *out, int max, char *err, int errlen);

/* After ac_basis_load_ao: the set numbered nset (NSET of its header), or the
   last set for nset <= 0. Its header goes to *info when info is not NULL.
   NBF must agree with the basis; l beyond NSYM get no orbitals. */
int ac_basis_load_ivcs(ac_basis *b, const char *ivcs_path, int nset, ac_ivcs_info *info,
                       char *err, int errlen);

int ac_basis_load(ac_basis *b, const char *ao_path, const char *vec_path,
                  char *err, int errlen);
void ac_basis_free(ac_basis *b);

/* R(r) of basis function i */
double ac_bfn_value(const ac_bfn *f, double r);

/* analytic integral of R_i R_j r^(2+p) dr over r >= 0 (p > -2l_i-l_j-3) */
double ac_bfn_moment(const ac_bfn *fi, const ac_bfn *fj, int p);

/* analytic <i| -1/2 nabla^2 - Z/r |j> (same l) */
double ac_bfn_h(const ac_bfn *fi, const ac_bfn *fj, double z);

/* the radial Laplacian (L R)(r) = R'' + 2R'/r - l(l+1)R/r^2 of a basis
   function, and the analytic integral of (L R_i)(L R_j) r^2 dr (same l),
   i.e. <nabla^2 i|nabla^2 j> = <i|p^4|j> */
double ac_bfn_lap(const ac_bfn *f, double r);
double ac_bfn_lap2(const ac_bfn *fi, const ac_bfn *fj);

#endif
