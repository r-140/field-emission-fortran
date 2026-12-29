/* EV-07G. Softened Coulomb Fourier modes (angular MEAN, no source-radius
 * factor) and analytic r,z derivatives. All sources have opposite images
 * at the planar anode. Surface Gauss weights include source radius/2. */
#include <math.h>
#include <stddef.h>
#define PI 3.14159265358979323846264338327950288
#define MAX_M 12
#define MAX_DEG 44
static double series[MAX_M+1][MAX_DEG+1];
static int initialized=0;
static void init_series(void){
    if(initialized)return;
    for(int m=0;m<=MAX_M;m++){
        series[m][0]=1.;
        for(int j=0;j<MAX_DEG;j++)series[m][j+1]=series[m][j]*(j+.5)*(j+m+.5)/((j+1.)*(j+m+1.));
    }
    initialized=1;
}

static inline void elliptic(double p,double *k,double *e){
    double a=1.,b=sqrt(p),sum=.5*(1.-p),mult=1.;
    for(int i=0;i<30;i++){
        double c=.5*(a-b); if(fabs(c)<=2e-16*a)break;
        sum+=mult*c*c;mult*=2.;double next=.5*(a+b);b=sqrt(a*b);a=next;
    }
    *k=PI/(2.*a);*e=(*k)*(1.-sum);
}

/* C_m = angular mean cos(m alpha)/R, plus analytic derivatives. For the
 * near branch use the differentiated short Legendre recurrence; away
 * from the singularity the convergent hypergeometric series is stable. */
static inline void terms(double r,double z,double s,double soft2,int n,int grad,
                         double *v,double *dr,double *dz){
    double ap=(r+s)*(r+s)+z*z+soft2,am=(r-s)*(r-s)+z*z+soft2;
    double hp=sqrt(ap),hm=sqrt(am),L=.5*(hp+hm),q=r*s/(L*L);
    if(q>.65){
        double k,e,A=r*r+s*s+z*z+soft2,B=2.*r*s,chi=A/B;
        elliptic(am/ap,&k,&e);
        v[0]=2*k/(PI*hp);
        if(grad){
            dr[0]=(e*(s*s-r*r+z*z+soft2)/am-k)/(PI*r*hp);
            dz[0]=-2*z*e/(PI*am*hp);
        }
        if(n){
            v[1]=(A*v[0]-2*hp*e/PI)/B;
            if(grad){
                dr[1]=(r*v[0]+A*dr[0]-s*v[1])/B;
                dz[1]=(z*v[0]+A*dz[0])/B;
            }
        }
        double chir=(r-s*chi)*2/B,chiz=2*z/B;
        for(int m=1;m<n;m++){
            v[m+1]=(2*m*chi*v[m]-(m-.5)*v[m-1])/(m+.5);
            if(grad){
                dr[m+1]=(2*m*(chir*v[m]+chi*dr[m])-(m-.5)*dr[m-1])/(m+.5);
                dz[m+1]=(2*m*(chiz*v[m]+chi*dz[m])-(m-.5)*dz[m-1])/(m+.5);
            }
        }
    }else{
        double x=q*q,P=1.,Pq=0.,Lr=0.,Lz=0.,qr=0.,qz=0.;
        if(grad){
            Lr=.5*((r+s)/hp+(r-s)/hm);Lz=.5*z*(1/hp+1/hm);
            qr=s/(L*L)-2*q*Lr/L;qz=-2*q*Lz/L;
        }
        for(int m=0;m<=n;m++){
            // All hypergeometric coefficients are positive and <=1. Select
            // degree so the omitted geometric upper bound is below 2e-16.
            int degree=x<1e-4?4:x<.001?5:x<.01?8:x<.04?12:x<.1?17:x<.25?29:MAX_DEG;
            double h=series[m][degree],dh=0.;
            for(int j=degree-1;j>=0;j--){
                if(grad)dh=dh*x+h;
                h=h*x+series[m][j];
            }
            v[m]=P*h/L;
            if(grad){
                double hq=2*q*dh;
                double vq=(Pq*h+P*hq)/L;
                dr[m]=vq*qr-v[m]*Lr/L;dz[m]=vq*qz-v[m]*Lz/L;
            }
            double a=(m+.5)/(m+1.);
            Pq=a*(P+q*Pq);P*=q*a;
        }
    }
}

/* coefficient (direct minus anode image) summed against complex weights.
 * Output [query][mode][component: potential,r,z][real,imag]. */
void sum_modes(size_t nq,size_t ns,int n,int grad,double gap,
          const double *r,const double *z,const double *sr,const double *sz,
          const double *soft,const double *wr,const double *wi,double *out){
    if(n>MAX_M||n<0)return;
    init_series();
    for(size_t i=0;i<nq;i++){
        double rr[MAX_M+1][3]={{0}},ii[MAX_M+1][3]={{0}};
        for(size_t j=0;j<ns;j++){
            double a[MAX_M+1],b[MAX_M+1],ar[MAX_M+1],az[MAX_M+1],br[MAX_M+1],bz[MAX_M+1];
            terms(r[i],z[i]-sz[j],sr[j],soft[j]*soft[j],n,grad,a,ar,az);
            terms(r[i],z[i]+sz[j]-2*gap,sr[j],soft[j]*soft[j],n,grad,b,br,bz);
            for(int m=0;m<=n;m++){
                double w=wr[m*ns+j],u=wi[m*ns+j],d=a[m]-b[m];
                rr[m][0]+=w*d;ii[m][0]+=u*d;
                if(grad){
                    double x=ar[m]-br[m],y=az[m]-bz[m];
                    rr[m][1]+=w*x;ii[m][1]+=u*x;rr[m][2]+=w*y;ii[m][2]+=u*y;
                }
            }
        }
        for(int m=0;m<=n;m++)for(int k=0;k<3;k++){
            size_t p=((i*(n+1)+m)*3+k)*2;out[p]=rr[m][k];out[p+1]=ii[m][k];
        }
    }
}

/* Surface Gauss influence, stored [mode][query][meridian panel]. Numerical
 * derivative selected in the outward normal direction if grad is set. */
void surface_modes(size_t nq,size_t np,size_t order,int n,int grad,double gap,
             const double *r,const double *z,const double *nr,const double *nz,
             const double *sr,const double *sz,const double *w,double *out){
    if(n>MAX_M||n<0)return;
    init_series();
    for(size_t i=0;i<nq;i++)for(size_t p=0;p<np;p++){
        double sums[MAX_M+1]={0};
        for(size_t l=0;l<order;l++){
            size_t j=p*order+l;
            double a[MAX_M+1],b[MAX_M+1],ar[MAX_M+1],az[MAX_M+1],br[MAX_M+1],bz[MAX_M+1];
            terms(r[i],z[i]-sz[j],sr[j],0.,n,grad,a,ar,az);
            terms(r[i],z[i]+sz[j]-2*gap,sr[j],0.,n,grad,b,br,bz);
            for(int m=0;m<=n;m++){
                sums[m]+=w[j]*(grad?((ar[m]-br[m])*nr[i]+(az[m]-bz[m])*nz[i]):a[m]-b[m]);
            }
        }
        for(int m=0;m<=n;m++)out[(m*nq+i)*np+p]=sums[m];
    }
}
