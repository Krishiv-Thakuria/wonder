// Conservative plane-of-sky screen for far.py. No inversion of the
// range/range-rate determinant. Nearly parallel sightlines still get tested.
#include <cmath>
#include <algorithm>
#include <cstdint>
extern "C" int64_t coarse(const double *p,const double *q,int64_t n,int64_t m,
                         double mu,double lower,double upper,int64_t *dst,int64_t cap) {
    int64_t count=0;
    for(int64_t j=0;j<n;j++){
        const double *x=p+8*j;
        for(int64_t k=0;k<m;k++){
            const double *y=q+8*k;
            if(std::abs(x[6]-y[6])>1.75)continue;
            double lx=x[2]-y[2],ly=x[3]-y[3];
            double rx=y[4]-x[4],ry=y[5]-x[5];
            double l2=lx*lx+ly*ly;
            if(l2<1e-30)continue;
            double z=(lx*rx+ly*ry)/l2;
            double dx=x[0]-y[0],dy=x[1]-y[1];
            double L=std::sqrt(l2),D=std::hypot(dx,dy);
            double maxjump=0.0027*D+1.2e-5+
                        (std::abs(x[7])+std::abs(y[7]))*std::clamp(z,lower,upper)*2.0/206264.806;
            if(z*L<lower*L-maxjump || z*L>upper*L+maxjump)continue;
            if(std::abs(lx*ry-ly*rx)>L*maxjump)continue;
            double v1=x[4]+z*x[2],v2=x[5]+z*x[3];
            double allowance=std::sqrt(2*mu/std::max(lower,z))+maxjump*(1+std::hypot(x[2],x[3])/L);
            if(std::hypot(v1,v2)>allowance)continue;
            if(count>=cap)return -1;
            dst[count++]=j*m+k;
        }
    }
    return count;
}
