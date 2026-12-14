// Batched version of Arc.grid for four equal-weight positions at W84.
// Input rows: TDB minus mean TDB, tangent x,y, observer in the local basis.
// State vectors are local, in AU and AU/day. Output RMS is in arcseconds.
#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>
using namespace std;
struct Ray {double t,x,y,a,b,c;};
struct State {double x,y,z,vx,vy,vz,r,loss;};
constexpr double C=299792.458*86400./149597870.7;
constexpr double mu=.0002959122082855911*1.00134184;
constexpr double as=206264.80624709636;
static inline double sq(double t){return t*t;}

static inline State fit(const Ray *u,double z,double vz,const double *scale){
    double dt[4],f[4],g[4],rho[4],rx[4],ry[4];
    double acc=-mu/(z*z*z);
    State s{};
    s.z=z;s.vz=vz;
    for(int j=0;j<4;++j)dt[j]=u[j].t-(z-u[j].c)/C;
    for(int it=0;it<2;++it){
        double a=0,b=0,d=0,x=0,y=0,vx=0,vy=0;
        for(int j=0;j<4;++j){
            double t=dt[j],h=t*t;
            f[j]=1+.5*acc*h-.5*acc*(vz/z)*(h*t);
            g[j]=t+acc*(h*t)/6.;
            rho[j]=z*f[j]+vz*g[j]-u[j].c;
            rx[j]=u[j].x*rho[j]+u[j].a;
            ry[j]=u[j].y*rho[j]+u[j].b;
            a+=sq(f[j]);b+=f[j]*g[j];d+=sq(g[j]);
            x+=f[j]*rx[j];y+=f[j]*ry[j];vx+=g[j]*rx[j];vy+=g[j]*ry[j];
        }
        double det=a*d-b*b;
        s.x=(d*x-b*vx)/det;s.y=(d*y-b*vy)/det;
        s.vx=(a*vx-b*x)/det;s.vy=(a*vy-b*y)/det;
        s.r=sqrt(sq(s.x)+sq(s.y)+sq(z));
        if(!it){
            acc=-mu/(s.r*s.r*s.r);
            for(int j=0;j<4;++j)dt[j]=u[j].t-rho[j]*scale[j]/C;
        }
    }
    if((sq(s.vx)+sq(s.vy)+sq(vz))*s.r>=2*mu){
        s.loss=numeric_limits<double>::infinity();
        return s;
    }
    for(int j=0;j<4;++j){
        double x=(f[j]*s.x+g[j]*s.vx-rx[j])/rho[j];
        double y=(f[j]*s.y+g[j]*s.vy-ry[j])/rho[j];
        s.loss+=sq(x)+sq(y);
    }
    s.loss*=sq(as);
    return s;
}

extern "C" void grid4(const Ray *rays,int n,const double *mesh,int cells,double *result){
    vector<pair<double,double>> coarse;
    coarse.reserve(cells);
    for(int i=0;i<n;++i){
        auto u=rays+4*i;
        auto out=result+9*i;
        double scale[4];
        for(int j=0;j<4;++j)scale[j]=sqrt(1+sq(u[j].x)+sq(u[j].y));
        State best{};
        best.loss=numeric_limits<double>::infinity();
        coarse.clear();
        for(int j=0;j<cells;++j){
            auto s=fit(u,mesh[2*j],mesh[2*j+1],scale);
            if(!isfinite(s.loss))continue;
            if(s.loss<best.loss)best=s;
            // Do not retain cells which are already too far from the best fit.
            if(s.loss<best.loss+9*.15*.15)coarse.emplace_back(s.r,s.loss);
        }
        if(!isfinite(best.loss))continue;
        double z=best.z,vz=best.vz,ve=sqrt(2*mu/z);
        for(int a=-15;a<=15;++a)for(int b=-30;b<=30;++b){
            auto s=fit(u,z*(1+b*(4./1400/30)),vz+ve*a*(3./35/15),scale);
            if(s.loss<best.loss)best=s;
        }
        double lo=best.r,hi=best.r;
        for(auto p:coarse)if(p.second<best.loss+9*.15*.15){
            lo=min(lo,p.first);hi=max(hi,p.first);
        }
        out[0]=best.x;out[1]=best.y;out[2]=best.z;
        out[3]=best.vx;out[4]=best.vy;out[5]=best.vz;
        out[6]=sqrt(best.loss/4);out[7]=lo;out[8]=hi;
    }
}
