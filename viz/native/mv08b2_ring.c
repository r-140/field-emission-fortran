/* MV-08B.2. Keep the scalar AGM for close rings and near-axis points.
 * Evaluate regular far-field blocks with the same K/E AGM recurrence,
 * using six updates and independent SIMD lanes. All sources are retained. */
#define ring_evaluate scalar_ring_evaluate
#include "ring_field.c"
#undef ring_evaluate

static inline void regular(double r, double dz, double s, double soft2,
                           double *v, double *gr, double *gz) {
    double c=(r-s)*(r-s)+dz*dz+soft2, d=(r+s)*(r+s)+dz*dz+soft2;
    double p=c/d, a=1., b=sqrt(p), sum=.5*(1.-p), multiplier=1.;
    for(int i=0;i<6;i++) {
        double u=.5*(a-b), next=.5*(a+b);
        sum+=multiplier*u*u;
        b=sqrt(a*b); a=next; multiplier*=2.;
    }
    double k=HALF_PI/a, e=k*(1.-sum), inv=1./sqrt(d);
    *v=k*inv;
    *gr=(e*(s*s-r*r+dz*dz+soft2)/c-k)*inv/(2.*r);
    *gz=-dz*e*inv/c;
}

void ring_evaluate(size_t nq,size_t ns,double gap,double vacuum,
                   const double *r,const double *z,const double *sr,
                   const double *sz,const double *soft,const double *weight,
                   int derivative,double *result) {
    for(size_t i=0;i<nq;i++) {
        double ri=fabs(r[i]), zi=z[i], sv=0., sgr=0., sgz=0.;
        for(size_t start=0;start<ns;start+=32) {
            size_t end=start+32<ns ? start+32:ns;
            int special=0;
            for(size_t j=start;j<end;j++) {
                double d1=zi-sz[j], d2=zi+sz[j]-2.*gap;
                double near=fmin(d1*d1,d2*d2)+soft[j]*soft[j];
                double far=fmax(d1*d1,d2*d2)+soft[j]*soft[j];
                double s=sr[j], plus=(ri+s)*(ri+s);
                if ((ri-s)*(ri-s)+near < .001*(plus+near) ||
                    ri*ri < 1.e-10*(plus+far) || ri==0.) {special=1;break;}
            }
            if(special) {
                for(size_t j=start;j<end;j++) {
                    if(weight[j]==0.) continue;
                    double va,ra=0.,za=0.,vb,rb=0.,zb=0.,a2=soft[j]*soft[j];
                    terms(ri,zi-sz[j],sr[j],a2,derivative,&va,&ra,&za);
                    terms(ri,zi+sz[j]-2.*gap,sr[j],a2,derivative,&vb,&rb,&zb);
                    sv+=weight[j]*(va-vb); sgr+=weight[j]*(ra-rb); sgz+=weight[j]*(za-zb);
                }
            } else {
                double v=0.,x=0.,y=0.;
                #pragma omp simd reduction(+:v,x,y)
                for(size_t j=start;j<end;j++) {
                    double va,ra,za,vb,rb,zb,a2=soft[j]*soft[j];
                    regular(ri,zi-sz[j],sr[j],a2,&va,&ra,&za);
                    regular(ri,zi+sz[j]-2.*gap,sr[j],a2,&vb,&rb,&zb);
                    v+=weight[j]*(va-vb); x+=weight[j]*(ra-rb); y+=weight[j]*(za-zb);
                }
                sv+=v; sgr+=x; sgz+=y;
            }
        }
        result[3*i]=vacuum-sv;
        result[3*i+1]=derivative?(r[i]<0.?sgr:-sgr):0.;
        result[3*i+2]=derivative?-sgz:0.;
    }
}
