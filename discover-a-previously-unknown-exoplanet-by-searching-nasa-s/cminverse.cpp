// Profile a line and two oppositely signed sinusoids on a frequency grid.
// For each crossing pair, give the later one the larger projected position.
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <array>
constexpr int count=26, phases=48;
using row=std::array<double,count>;
const double twopi=2*std::acos(-1.);
int main(int argc,char**){
    const bool circular=argc>1;
    row t{},n{},y{},co{},si{},x{},weight{};
    for(int i=0;i<count;i++){
        if(std::scanf("%lf %lf %lf",&t[i],&n[i],&y[i])!=3) return 1;
        if(i%2 && (!(t[i]>t[i-1]) || n[i]!=n[i-1]))return 2;
    }
    const int nf=int(std::ceil((2.5-1./6)*24*(t.back()-t.front())));
    for(int j=0;j<=nf;j++){
        const double f=1./6+(2.5-1./6)*j/nf;
        for(int i=0;i<count;i++){
            const double a=twopi*f*t[i];
            si[i]=std::sin(a); co[i]=std::cos(a);
        }
        std::array<double,5> best{1e300};
        for(int k=0;k<phases;k++){
            const double ph=0.5*k/phases;
            const double c=std::cos(twopi*ph),s=std::sin(twopi*ph);
            for(int i=0;i<count;i+=2){
                double a=si[i]*c+co[i]*s, b=si[i+1]*c+co[i+1]*s;
                double sign=a+b>=0?1.:-1.;
                x[i]=-sign*a; x[i+1]=sign*b;
            }
            weight.fill(1.);
            double a=0,b=0,d=0,loss=0;
            for(int step=0;step<4;step++){
                // Weighted centered regression on cycle and signed sine.
                double sw=0,sn=0,sx=0,sy=0,nn=0,nx=0,ny=0,xx=0,xy=0;
                for(int i=0;i<count;i++){
                    const double w=weight[i],h=n[i],u=x[i],v=y[i];
                    sw+=w;sn+=w*h;sx+=w*u;sy+=w*v;
                    nn+=w*h*h;nx+=w*h*u;ny+=w*h*v;
                    xx+=w*u*u;xy+=w*u*v;
                }
                nn-=sn*sn/sw;nx-=sn*sx/sw;ny-=sn*sy/sw;
                xx-=sx*sx/sw;xy-=sx*sy/sw;
                const double det=nn*xx-nx*nx;
                if(det<1e-8){loss=1e301;break;}
                d=(xy*nn-ny*nx)/det;
                if(circular) d=1440*std::cbrt(27.9332/(f*f))/(2*twopi);
                if(d<=0){loss=1e301;break;}
                b=(ny*xx-xy*nx)/det;
                if(circular) b=(ny-d*nx)/nn;
                a=(sy-sn*b-sx*d)/sw;
                loss=0;
                for(int i=0;i<count;i++){
                    const double u=(y[i]-a-b*n[i]-d*x[i])/15.;
                    const double q=std::sqrt(1+u*u);
                    weight[i]=1/q;
                    loss+=q-1.;
                }
            }
            if(loss<best[0]) best={loss,ph,a,b,d};
        }
        std::printf("%.17g %.17g %.17g %.17g %.17g %.17g\n",f,best[0],best[1],best[2],best[3],best[4]);
    }
}
