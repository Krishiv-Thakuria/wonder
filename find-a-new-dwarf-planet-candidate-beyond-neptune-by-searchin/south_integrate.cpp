// Reversible fourth-order composition of drift-kick steps, JPL ephemerides
// at each force evaluation. One batch of independent massless particles.
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>
using namespace std;
struct V {
    double x,y,z;
    V operator+(V a) const{return {x+a.x,y+a.y,z+a.z};}
    V operator-(V a) const{return {x-a.x,y-a.y,z-a.z};}
    V operator*(double h) const{return {x*h,y*h,z*h};}
};
static double sq(V d){return d.x*d.x+d.y*d.y+d.z*d.z;}
struct S {V p,v;};
struct Body {V p; double mu;};
struct Bin {double start,h; V earth; double lower,upper;};
struct Query {double t; V observer,u;};
static V acceleration(V p,const Body *b){
    V a={0,0,0};
    for(int i=0;i<10;i++){
        V d=b[i].p-p;
        double rr=sq(d);
        a=a+d*(b[i].mu/(rr*sqrt(rr)));
    }
    return a;
}
constexpr int N=12;
static int idx(double v){return min(N-1,max(0,int((v+1)*(.5*N))));}
static V point(const S&a,const S&b,double h,double s){
    double t=s/h;
    return a.p+(b.p-a.p)*(t*t*(3.-2.*t))+(a.v*((1.-t)*(1.-t))-b.v*(t*(1.-t)))*s;
}
extern "C" int scan(const S* states,int n,const Body *planets,const Bin* grid,int steps,
                     const Query *q,const char* filename,double limit,double angular){
    FILE* out=fopen(filename,"w");
    if(!out)return 1;
    fprintf(out,"query,particle,arcsec,distance\n");
    double w=1./(2.-cbrt(2.)),v=1.-2.*w;
    vector<S> y(states,states+n);
    vector<V> acc(n);
    for(int j=0;j<n;j++)acc[j]=acceleration(y[j].p,planets);
    vector<vector<int>> cells(N*N*N);
    vector<int> used;
    int found=0;
    for(int k=0;k<steps;k++){
        auto& g=grid[k];
        const Body *b=planets+30*k;
        double h=g.h;
        for(int z:used)cells[z].clear();
        used.clear();
        for(int a=int(g.lower);a<g.upper;a++){
            V d=q[a].u;
            for(int ix=idx(d.x-angular);ix<=idx(d.x+angular);ix++)
             for(int iy=idx(d.y-angular);iy<=idx(d.y+angular);iy++)
              for(int iz=idx(d.z-angular);iz<=idx(d.z+angular);iz++){
                int z=(ix*N+iy)*N+iz;
                if(cells[z].empty())used.push_back(z);
                cells[z].push_back(a);
              }
        }
        for(int j=0;j<n;j++){
            S a=y[j],r=a;
            r.v=r.v+acc[j]*(.5*w*h);
            r.p=r.p+r.v*(w*h);
            r.v=r.v+acceleration(r.p,b+10)*(.5*(v+w)*h);
            r.p=r.p+r.v*(v*h);
            r.v=r.v+acceleration(r.p,b+20)*(.5*(v+w)*h);
            r.p=r.p+r.v*(w*h);
            acc[j]=acceleration(r.p,b+30);
            r.v=r.v+acc[j]*(.5*w*h);
            y[j]=r;
            if(used.empty())continue;
            V center=(a.p+r.p)*.5-g.earth;
            double dist=sqrt(sq(center));
            V u=center*(1./dist);
            auto& vlist=cells[(idx(u.x)*N+idx(u.y))*N+idx(u.z)];
            for(int m:vlist){
                auto& f=q[m];
                if(sq(f.u-u)>angular*angular)continue;
                double t=f.t-g.start;
                V d=point(a,r,h,t-dist/173.14463268467)-f.observer;
                double rho=sqrt(sq(d));
                if(sq(d-f.u*rho)>4.e-8*rho*rho)continue;
                for(int it=0;it<2;it++){
                    d=point(a,r,h,t-rho/173.14463268467)-f.observer;
                    rho=sqrt(sq(d));
                }
                double sep=sqrt(sq(d-f.u*rho))/rho*206264.80624709636;
                if(sep<limit){
                    fprintf(out,"%d,%d,%.7f,%.9f\n",m,j,sep,rho);
                    if(++found>=200000){fclose(out);return 2;}
                }
            }
        }
    }
    fclose(out);
    return 0;
}
