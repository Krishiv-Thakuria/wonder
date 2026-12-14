// Match predicted directions at each exact exposure, including light time.
// All states use the same orthonormal field frame. The survey positions
// are gnomonic tangent coordinates sorted by exposure and then x.
#include <algorithm>
#include <cmath>
#include <cstdio>
using namespace std;
constexpr double AS=206264.80624709636, C=173.1446326846693;
#ifndef COARSE_SEARCH
#define COARSE_SEARCH 20.0
#endif
constexpr double radius_search=COARSE_SEARCH;
struct V {
    double x,y,z;
    V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
    V operator*(double s)const{return {x*s,y*s,z*s};}
    double dot(V b)const{return x*b.x+y*b.y+z*b.z;}
    double len()const{return sqrt(dot(*this));}
};
struct State{V x,v;double epoch,used[4];};
struct Exposure{V obs;double time,start,stop;};
struct Target{double x,y;};
struct Ellipse {
    double r,a,n,ec,es;
    V x,v;
    Ellipse(State s,double mu):x(s.x),v(s.v){
        r=x.len();a=1./(2./r-v.dot(v)/mu);
        n=sqrt(mu/(a*a*a));ec=1.-r/a;es=x.dot(v)/sqrt(mu*a);
    }
    V drift(double t)const {
        double m=n*t,u=m*a/r;
        for(int j=0;j<12;j++){
            double sn=sin(u),cs=cos(u);
            double du=(u-ec*sn+es*(1.-cs)-m)/(1.-ec*cs+es*sn);
            u-=du;if(abs(du)<2.e-13)break;
        }
        double h=sin(.5*u);
        return x*(1.-2.*h*h*a/r)+v*(t+(sin(u)-u)/n);
    }
    V predict(const Exposure& e,double dt)const{
        double lag=dt-r/C;
        V q;
        for(int j=0;j<3;j++){
            q=drift(lag)-e.obs;
            lag=dt-q.len()/C;
        }
        return q;
    }
};
extern "C" int extra(const State* s,int n,const Exposure* exp,int m,const Target* p,
                     const char* filename,double mu,double radius,double window,long long* stats){
    FILE* f=fopen(filename,"w");
    if(!f)return 1;
    fprintf(f,"trial,member,dx,dy\n");
    for(int i=0;i<n;i++){
        auto& a=s[i];
        Ellipse path(a,mu);
        if(!(path.a>0)){fclose(f);return 2;}
        for(int j=0;j<m;j++){
            auto& e=exp[j];
            double gap=1e8;
            for(double t:a.used)gap=min(gap,abs(e.time-t));
            if(gap<.55||gap>window)continue;
            stats[0]++;
            V q=path.predict(e,e.time-a.epoch);
            if(!(q.z>0))continue;
            double x=AS*q.x/q.z,y=AS*q.y/q.z;
            if(x*x+y*y>radius*radius)continue;
            stats[1]++;
            const Target* end=p+(int)e.stop;
            const Target* near=lower_bound(p+(int)e.start,end,x-radius_search,
                    [](Target a,double b){return a.x<b;});
            for(;near<end && near->x<=x+radius_search;near++){
                double dx=near->x-x,dy=near->y-y;
                if(dx*dx+dy*dy>radius_search*radius_search)continue;
                stats[2]++;
                fprintf(f,"%d,%ld,%.9g,%.9g\n",i,(long)(near-p),dx,dy);
                if(stats[2]>250000){fclose(f);return 3;}
            }
        }
    }
    fclose(f);return 0;
}
