// Massless body under the two stars of CM Dra. Units are binary separation and days.
// Pre-tabulated stellar separation vectors every half-step. Ordinary RK4 with
// cubic Hermite interpolation. Input times are offsets in days from the state.
#include <cmath>
#include <vector>
#include <algorithm>
struct Triple {
    double x,y,z;
    Triple operator+(Triple b)const{return {x+b.x,y+b.y,z+b.z};}
    Triple operator*(double c)const{return {x*c,y*c,z*c};}
    double inv3()const{double q=x*x+y*y+z*z;return 1/(q*std::sqrt(q));}
};
struct State {
    Triple r,v;
    State operator+(State b)const{return {r+b.r,v+b.v};}
    State operator*(double f)const{return {r*f,v*f};}
};
static State rate(State a,const double* binary,double mu,double f) {
    Triple b{binary[0],0,binary[1]};
    Triple fromA=a.r+b*f,fromB=a.r+b*(f-1);
    return {a.v,fromA*(-mu*(1-f)*fromA.inv3())+fromB*(-mu*f*fromB.inv3())};
}
extern "C" int arc(double h,int limit,double mu,double f,const double* binary,
                     const double* state,int n,const double* times,double* out){
    double start=0,end=0;
    for(int i=0;i<n;i++){
        if(!std::isfinite(times[i]))return -1;
        start=std::min(start,times[i]);end=std::max(end,times[i]);
    }
    if(std::max(-start,end)>h*(limit-2))return -2;
    int lo=std::floor(start/h),hi=std::floor(end/h)+1;
    std::vector<State> traj(hi-lo+1);
    State* origin=traj.data()-lo;
    *origin={{state[0],state[1],state[2]},{state[3],state[4],state[5]}};
    binary+=4*limit;
    for(int sign:{-1,1}){
        double step=sign*h;
        for(int j=0;j!=(sign<0?lo:hi);j+=sign){
            const double* b=binary+4*j;
            State a=origin[j];
            State k1=rate(a,b,mu,f);
            State k2=rate(a+k1*(step*.5),b+2*sign,mu,f);
            State k3=rate(a+k2*(step*.5),b+2*sign,mu,f);
            State k4=rate(a+k3*step,b+4*sign,mu,f);
            origin[j+sign]=a+(k1+k2*2+k3*2+k4)*(step/6);
        }
    }
    for(int i=0;i<n;i++){
        int j=std::floor(times[i]/h);
        double u=times[i]/h-j, b=u*u*(3-2*u), c=u*(1-u)*(1-u),d=u*u*(u-1);
        State a0=origin[j],a1=origin[j+1];
        Triple r=a0.r*(1-b)+a1.r*b+a0.v*(c*h)+a1.v*(d*h);
        double w=6*u*(1-u)/h;
        Triple v=a0.r*(-w)+a1.r*w+a0.v*(1-4*u+3*u*u)+a1.v*(3*u*u-2*u);
        out[6*i]=r.x;out[6*i+1]=r.y;out[6*i+2]=r.z;
        out[6*i+3]=v.x;out[6*i+4]=v.y;out[6*i+5]=v.z;
    }
    return 0;
}
