/*
 * Optional EV-06D trajectory evaluator. Same ring potential and analytic
 * derivatives as ev06d_transport.py, with K/E evaluated by the arithmetic-
 * geometric mean (AGM). No changes to the BEM geometry or source quadrature.
 */
#include <math.h>
#include <stddef.h>

#define HALF_PI 1.57079632679489661923132169163975144

/* p=1-m; avoid subtracting m from 1 near a coincident ring. */
static inline void elliptic(double p, double *k, double *e, int derivative) {
    double a=1., b=sqrt(p), sum=.5*(1.-p), multiplier=1.;
    if (!(p>0. && p<=1.00000000000001)) { *k=NAN; *e=NAN; return; }
    for (int i=0; i<30; ++i) {
        double c=.5*(a-b);
        if (fabs(c)<=2e-16*a) break;
        if (derivative) sum += multiplier*c*c;
        multiplier *= 2.;
        double next=.5*(a+b);
        b=sqrt(a*b); a=next;
    }
    *k=HALF_PI/a;
    *e=derivative ? (*k)*(1.-sum) : 0.;
}

static inline void terms(double r, double dz, double s, double soft2,
                         int derivative, double *v, double *gr, double *gz) {
    double c=(r-s)*(r-s)+dz*dz+soft2;
    double d=(r+s)*(r+s)+dz*dz+soft2;
    double root=sqrt(d), k, e;
    elliptic(c/d,&k,&e,derivative);
    *v=k/root;
    if (!derivative) return;
    *gz=-dz*e/(c*root);
    if (r<1.e-5*root) {
        double a=s*s+dz*dz+soft2;
        *gr=HALF_PI*r*(s*s/2.-dz*dz-soft2)/(a*a*sqrt(a));
    } else {
        *gr=(e*(s*s-r*r+dz*dz+soft2)/c-k)/(2.*r*root);
    }
}

/* Sum signed ring sources and their opposite images. Output V, Vr, Vz. */
void ring_evaluate(size_t nq, size_t ns, double gap, double vacuum,
                   const double *r, const double *z, const double *sr,
                   const double *sz, const double *soft, const double *weight,
                   int derivative, double *result) {
    for (size_t i=0; i<nq; ++i) {
        double sv=0., sgr=0., sgz=0., ri=fabs(r[i]), zi=z[i];
        for (size_t j=0; j<ns; ++j) {
            double va=0.,ra=0.,za=0.,vb=0.,rb=0.,zb=0.;
            if (weight[j]==0.) continue;
            double a2=soft[j]*soft[j];
            terms(ri,zi-sz[j],sr[j],a2,derivative,&va,&ra,&za);
            terms(ri,zi+sz[j]-2.*gap,sr[j],a2,derivative,&vb,&rb,&zb);
            sv += weight[j]*(va-vb);
            if (derivative) { sgr += weight[j]*(ra-rb); sgz += weight[j]*(za-zb); }
        }
        result[i*3]=vacuum-sv;
        result[i*3+1]=r[i]<0. ? sgr : -sgr;
        result[i*3+2]=-sgz;
    }
}
