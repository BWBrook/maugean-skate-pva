/* Count integration for the independent rank experiment only.
   Input offsets are year-by-structural row, before multiplying by rate.
   Cache each NB coefficient for a batch of simulated datasets. The first
   three and all six counts then use the same global size, soak and rate.
   No random generator or parameter selection in this routine. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <math.h>

static double log_average(const double *v, int n) {
    double upper = v[0];
    for (int i=1; i<n; ++i) if (v[i]>upper) upper = v[i];
    double total = 0;
    for (int i=0; i<n; ++i) total += exp(v[i]-upper);
    return upper+log(total/n);
}

static SEXP count_pair(SEXP relative, SEXP exposures, SEXP rates, SEXP sizes, SEXP surveys) {
    /* Matrices have six rows, one per survey occasion. */
    if (!isReal(relative) || !isMatrix(relative) || nrows(relative)!=6 ||
        !isReal(exposures) || !isMatrix(exposures) || nrows(exposures)!=6 ||
        !isReal(surveys) || !isMatrix(surveys) || nrows(surveys)!=6 ||
        !isReal(rates) || !isReal(sizes)) error("Expected numeric count grids");
    const int n = ncols(relative), b = ncols(surveys), nk = length(sizes);
    const int nr = length(rates), nd = ncols(exposures);
    if (n<1 || n>1000000 || b<1 || b>128 || nk<1 || nk>12 ||
        nr<1 || nr>1024 || nd<1 || nd>12) error("Invalid calibration dimensions");
    const int nodes = nk*nr*nd;
    const double *rel = REAL(relative), *eff = REAL(exposures), *r = REAL(rates);
    const double *k = REAL(sizes), *y = REAL(surveys);
    for (int i=0; i<n*6; ++i)
        if (!R_FINITE(rel[i]) || rel[i]<=0) error("Invalid vulnerability");
    for (int i=0; i<nd*6; ++i)
        if (!R_FINITE(eff[i]) || eff[i]<=0) error("Invalid exposure");
    for (int i=0; i<nr; ++i)
        if (!R_FINITE(r[i]) || r[i]<=0) error("Invalid rate");
    for (int i=0; i<nk; ++i)
        if (!R_FINITE(k[i]) || k[i]<=0) error("Invalid NB size");
    for (int i=0; i<b*6; ++i)
        if (!R_FINITE(y[i]) || y[i]<0 || y[i]!=floor(y[i])) error("Invalid catch");
    SEXP out = PROTECT(alloc3DArray(REALSXP,n,b,2));
    double *answer = REAL(out);
    double *base = (double *)R_alloc(2*b*nk,sizeof(double));
    double *coef = (double *)R_alloc(8*nodes,sizeof(double));
    double *tmp = (double *)R_alloc(2*nodes,sizeof(double));
    for (int s=0; s<b; ++s) for (int h=0; h<nk; ++h) {
        double factor=0;
        for (int t=0; t<6; ++t) {
            const double v = y[6*s+t];
            factor += lgamma(v+k[h])-lgamma(k[h])-lgamma(v+1);
            if (t==2) base[2*(s*nk+h)] = factor;
        }
        base[2*(s*nk+h)+1] = factor;
    }
    for (int i=0; i<n; ++i) {
        if (!(i%1024)) R_CheckUserInterrupt();
        for (int h=0; h<nk; ++h) for (int d=0; d<nd; ++d)
            for (int a=0; a<nr; ++a) {
                double *q = coef+8*((h*nd+d)*nr+a);
                double factor=0;
                for (int t=0; t<6; ++t) {
                    const double mu = rel[6*i+t]*eff[6*d+t]*r[a];
                    factor -= k[h]*log1p(mu/k[h]);
                    q[t] = -log1p(k[h]/mu);
                    if (t==2) q[6]=factor;
                }
                q[7]=factor;
            }
        for (int s=0; s<b; ++s) {
            const double *v = y+6*s;
            for (int h=0; h<nk; ++h) {
                const double *c = base+2*(s*nk+h);
                for (int a=h*nd*nr; a<(h+1)*nd*nr; ++a) {
                    const double *q = coef+8*a;
                    const double early = v[0]*q[0]+v[1]*q[1]+v[2]*q[2];
                    tmp[a] = c[0]+q[6]+early;
                    tmp[nodes+a] = c[1]+q[7]+early+v[3]*q[3]+v[4]*q[4]+v[5]*q[5];
                }
            }
            answer[i+n*s] = log_average(tmp,nodes);
            answer[i+n*(s+b)] = log_average(tmp+nodes,nodes);
        }
    }
    UNPROTECT(1);
    return out;
}
static const R_CallMethodDef methods[] = {
    {"count_pair",(DL_FUNC)&count_pair,5},
    {NULL,NULL,0}
};
void attribute_visible R_init_v1_rank_counts(DllInfo *info) {
    R_registerRoutines(info,NULL,methods,NULL,NULL);
    R_useDynamicSymbols(info,FALSE);
    R_forceSymbols(info,TRUE);
}
