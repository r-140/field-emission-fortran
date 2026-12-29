/* Optional EV-07F Fourier potential evaluator. Identical quadrature points,
 * Fourier coefficients and image signs as the Python reference. */
#include <math.h>
#include <stddef.h>
#define PI 3.14159265358979323846264338327950288
#define MAX_MODE 6

/* AGM for complete elliptic K and E, p = complementary parameter. */
static inline void elliptic(double p, double *k, double *e) {
    double a=1., b=sqrt(p), sum=.5*(1.-p), multiplier=1.;
    for (int i=0;i<30;++i) {
        double c=.5*(a-b);
        if (fabs(c)<=2e-16*a) break;
        sum+=multiplier*c*c; multiplier*=2.;
        double next=.5*(a+b);
        b=sqrt(a*b); a=next;
    }
    *k=PI/(2.*a); *e=(*k)*(1.-sum);
}

static inline void modes(double r,double z,double s,int mmax,double *c) {
    double hp=hypot(r+s,z),hm=hypot(r-s,z),L=.5*(hp+hm),q=r*s/(L*L);
    if(q>.45) {
        double k,e,A=r*r+s*s+z*z,B=2.*r*s;
        elliptic((hm/hp)*(hm/hp),&k,&e);
        c[0]=s*k/(PI*hp);
        if(mmax) c[1]=(A*c[0]-s*hp*e/PI)/B;
        for(int m=1;m<mmax;m++) c[m+1]=(2*m*A/B*c[m]-(m-.5)*c[m-1])/(m+.5);
    } else {
        /* Absolutely convergent hypergeometric series, q^2 <= 0.2025. */
        double x=q*q,pref=s/(2.*L);
        for(int m=0;m<=mmax;m++) {
            double h=1.,term=1.;
            for(int j=0;j<100;j++) {
                term*=x*(j+.5)*(j+m+.5)/((j+1.)*(j+m+1.));
                h+=term;
                if(term<2e-16*h)break;
            }
            c[m]=pref*h;
            pref*=q*(m+.5)/(m+1.);
        }
    }
}

/* Output complex modal potential drops (real, imaginary interleaved). */
void fourier_modes(size_t nq,size_t ns,int mmax,double gap,
                   const double *r,const double *z,const double *sr,const double *sz,
                   const double *wr,const double *wi,double *out) {
    if(mmax>MAX_MODE||mmax<0)return;
    for(size_t i=0;i<nq;i++) {
        double re[MAX_MODE+1]={0},im[MAX_MODE+1]={0};
        for(size_t j=0;j<ns;j++) {
            double a[MAX_MODE+1],b[MAX_MODE+1];
            modes(r[i],z[i]-sz[j],sr[j],mmax,a);
            modes(r[i],z[i]+sz[j]-2.*gap,sr[j],mmax,b);
            for(int m=0;m<=mmax;m++) {
                double d=b[m]-a[m];
                re[m]+=d*wr[m*ns+j]; im[m]+=d*wi[m*ns+j];
            }
        }
        for(int m=0;m<=mmax;m++) {
            size_t k=2*(i*(mmax+1)+m);
            out[k]=re[m];out[k+1]=im[m];
        }
    }
}
