// Edge-on, planar stellar and planetary gravity. Times are days and lengths AU.
// Integrate relative to the star, including its acceleration from all planets.
// Arguments come from pull1438.py in the companion folder.
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
using Vec = std::array<double,12>;
using Triple = std::array<double,3>;

Vec rhs(const Vec &q, const Triple &gm, const double mu){
    Vec d{};
    double sx=0,sy=0;
    for(int i=0;i<3;i++){
        int j=2*i;
        double x=q[j], y=q[j+1], r2=x*x+y*y;
        double f=1/(r2*std::sqrt(r2));
        d[j]=q[j+6]; d[j+1]=q[j+7];
        sx+=gm[i]*x*f; sy+=gm[i]*y*f;
        d[j+6]=-mu*x*f; d[j+7]=-mu*y*f;
    }
    for(int i=0;i<3;i++){
        int j=2*i;
        d[j+6]-=sx;d[j+7]-=sy;
        for(int k=i+1;k<3;k++){
            int l=2*k;
            double x=q[l]-q[j],y=q[l+1]-q[j+1],r2=x*x+y*y;
            double f=1/(r2*std::sqrt(r2));
            d[j+6]+=gm[k]*x*f;d[j+7]+=gm[k]*y*f;
            d[l+6]-=gm[i]*x*f;d[l+7]-=gm[i]*y*f;
        }
    }
    return d;
}

Vec step(const Vec &v,const Vec &dv,double h){
    Vec q;
    for(int j=0;j<12;j++) q[j]=v[j]+h*dv[j];
    return q;
}

int main(){
    const double pi=std::acos(-1.);
    double t0,t1,h,mu;
    if(!(std::cin>>t0>>t1>>h>>mu))return 1;
    if(h<.00025||h>.04||t1-t0>5000||t1<=t0||mu<=0)return 2;
    Triple gm;
    Vec q{};
    for(int i=0;i<3;i++){
        double p,e;
        if(!(std::cin>>p>>e>>gm[i])||p<1||p>20||gm[i]<0)return 3;
        double n=2*pi/p;
        double a=std::cbrt((mu+gm[i])/(n*n));
        double angle=n*(t0-e);
        q[2*i]=a*std::sin(angle);q[2*i+1]=a*std::cos(angle);
        q[2*i+6]=n*q[2*i+1];q[2*i+7]=-n*q[2*i];
    }
    std::cout<<std::setprecision(16);
    const int end=int(std::ceil((t1-t0)/h));
    for(int k=0;k<end;k++){
        const Vec k1=rhs(q,gm,mu);
        const Vec k2=rhs(step(q,k1,h/2),gm,mu);
        const Vec k3=rhs(step(q,k2,h/2),gm,mu);
        const Vec k4=rhs(step(q,k3,h),gm,mu);
        Vec w;
        for(int j=0;j<12;j++) w[j]=q[j]+h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]);
        for(int j=0;j<6;j+=2){
            if(q[j]<0. && w[j]>=0. && q[j+1]>0.){
                // Zero of the cubic Hermite interpolant with the endpoint velocities.
                double l=0.,r=1.;
                for(int it=0;it<38;it++){
                    double u=(l+r)*.5,v=1-u;
                    double x=(1+2*u)*v*v*q[j]+u*v*v*h*q[j+6]
                        +(1+2*v)*u*u*w[j]-v*u*u*h*w[j+6];
                    if(x<0.) l=u;else r=u;
                }
                std::cout<<j/2<<' '<<t0+(k+.5*(l+r))*h<<'\n';
            }
        }
        q=w;
    }
}
