// Four-night matching directly in projective coordinates, without a range grid.
// Observational tangent coordinates in arcsec. Observer in AU, xy scaled by AS.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>
using namespace std;
using count_t=long long;
struct XY {
    double x,y;
    XY operator+(XY q) const{return {x+q.x,y+q.y};}
    XY operator-(XY q) const{return {x-q.x,y-q.y};}
    XY operator*(double k) const{return {x*k,y*k};}
};
inline double dot(XY a,XY b){return a.x*b.x+a.y*b.y;}
inline double size2(XY x){return dot(x,x);}
inline double mag(XY x){return sqrt(size2(x));}
struct Obs {
    double t;
    XY h, o;
    double oz, m;
    XY b()const{return o-h*oz;}
};
struct Visit {int lo,hi;};
struct Hit {int j; XY a,b,c;};
#ifdef VISIT_BINS
#include "survey_bins.hpp"
#endif
constexpr double A=206264.80624709636; // arcsec per radian
constexpr double vesc=.02436; // sqrt(2 GM) in AU^1.5/day
constexpr double gmin=1./1800, gmax=1./26.;
constexpr double tol=1.0;
#ifdef WITH_PAIR
// Exactly one short gap of 18 minutes to 0.4 day, two long gaps.
constexpr double gap=.0125;
#else
constexpr double gap=.55;
#endif
inline bool range(XY dh,XY db,double dt,double& low,double& high){
    // |dh + g db| <= escape(g) * g * dt. Tighten outer
    // bound using successively smaller upper bounds on inverse depth.
    double n=dot(db,db);
    if(n<1.e-8)return false;
    double g=-dot(dh,db)/n;
    double perp=size2(dh+db*g);
    low=gmin; high=gmax;
    for(int k=0;k<4;k++){
        double mx=tol+1.11*A*vesc*sqrt(high)*high*dt;
        if(mx*mx<perp)return false;
        double dif=sqrt((mx*mx-perp)/n);
        low=max(low,g-dif); high=min(high,g+dif);
        if(high<low)return false;
    }
    return true;
}
extern "C" int quad_range(const Obs *p,int n,const char *filename,count_t *cnt,double maxspan,
                          int first_lo,int first_hi){
    vector<Visit> visits;
    for(int i=0;i<n;){
        int end=i+1;
        while(end<n&&p[end].t==p[i].t)++end;
        visits.push_back({i,end});
        i=end;
    }
#ifdef VISIT_BINS
    vector<VisitBins> bins;
    bins.reserve(visits.size());
    for(auto v:visits)bins.emplace_back(p,v);
#endif
    auto out=fopen(filename,"w");
    if(!out)return 1;
    fprintf(out,"i,j,k,l,g,w,rms,speed\n");
    vector<Hit> inside;
    for(int iv=0;iv<(int)visits.size();iv++){
        auto first=visits[iv];
        if(first.lo<first_lo||first.lo>=first_hi)continue;
        const auto& a=p[first.lo];
        for(int lv=iv+3;lv<(int)visits.size();lv++){
            auto last=visits[lv];
            const auto& b=p[last.lo];
            double T=b.t-a.t;
            if(T<3.0)continue;
            if(T>maxspan)break;
            cnt[0]+=(count_t)(first.hi-first.lo)*(last.hi-last.lo);
            for(int i=first.lo;i<first.hi;i++){
                XY x=p[i].h, u=p[i].b();
                // Conservative upper bound for 26 au, with projection margin.
                double reach=tol+T*196;
                auto cmp=[](const Obs& q,double v){return q.h.x<v;};
                int l0=lower_bound(p+last.lo,p+last.hi,x.x-reach,cmp)-p;
                for(int l=l0;l<last.hi && p[l].h.x<=x.x+reach;l++){
                    if(abs(p[i].m-p[l].m)>1.36)continue;
                    XY d=p[l].h-x, e=p[l].b()-u;
                    if(size2(d)<2.25||size2(d)>reach*reach)continue;
                    double lo,hi;
                    if(!range(d,e,T,lo,hi))continue;
                    cnt[1]++;
                    double mid=(lo+hi)*.5;
                    double maxw=1.08*vesc*sqrt(hi)*hi;
                    inside.clear();
                    for(int jv=iv+1;jv<lv;jv++){
                        auto q=visits[jv];
                        const auto& r=p[q.lo];
                        double dt=r.t-a.t, f=dt/T;
                        if(dt<gap||T-dt<gap)continue;
                        XY ref=x+d*f, bm=u+e*f;
                        // Bound the full allowed interval in inverse depth and
                        // radial velocity before searching the sorted visit.
                        XY target=(ref+(bm-r.o)*mid)*(1./(1-r.oz*mid));
                        double spread=mag(r.o-target*r.oz-bm)*.5*(hi-lo);
                        double stretch=dt*maxw;
                        double radius=(tol+spread+stretch*mag(target-p[l].h))/
                                      (1-abs(r.oz)*hi-stretch);
#ifdef VISIT_BINS
                        int j0=bins[jv].start(p,q,target.x-radius);
#else
                        int j0=lower_bound(p+q.lo,p+q.hi,target.x-radius,cmp)-p;
#endif
                        for(int j=j0;j<q.hi&&p[j].h.x<=target.x+radius;j++){
                            if(abs(p[j].h.y-target.y)>radius)continue;
                            if(abs(p[j].m-p[i].m)>1.36||abs(p[j].m-p[l].m)>1.36)continue;
                            Hit h{j,p[j].h-ref,p[j].b()-bm,(p[j].h-p[l].h)*dt};
                            double gg=clamp(-dot(h.a,h.b)/max(1.e-20,size2(h.b)),lo,hi);
                            if(mag(h.a+h.b*gg)>tol+maxw*mag(h.c))continue;
                            cnt[2]++;
                            for(const auto& prev:inside){
                                int k=prev.j;
                                if(r.t-p[k].t<gap||abs(p[j].m-p[k].m)>1.36)continue;
#ifdef WITH_PAIR
                                double gaps[]={p[k].t-a.t,r.t-p[k].t,b.t-r.t};
                                int shortcount=0, longcount=0;
                                for(double delta:gaps){
                                    shortcount+=delta<=.4;
                                    longcount+=delta>=.55;
                                }
                                if(shortcount!=1||longcount!=2)continue;
#endif
                                cnt[3]++;
                                // Ridge prior on the radial component to keep
                                // near-collinear short arcs numerically stable.
                                double bb=size2(h.b)+size2(prev.b), cc=size2(h.c)+size2(prev.c);
                                double bc=dot(h.b,h.c)+dot(prev.b,prev.c);
                                double ab=dot(h.a,h.b)+dot(prev.a,prev.b);
                                double ac=dot(h.a,h.c)+dot(prev.a,prev.c);
                                double ridge=pow(.30/maxw,2);
                                double det=bb*(cc+ridge)-bc*bc;
                                if(det<=0)continue;
                                double g=clamp((ac*bc-ab*(cc+ridge))/det,lo,hi);
                                double v=1.10*vesc*sqrt(g)*g;
                                double w=clamp((-ac-bc*g)/(cc+ridge),-v,v);
                                XY vel=(d+e*g)*(1./T)+p[l].h*w;
                                double speed=sqrt(size2(vel)/(A*A)+w*w);
                                if(speed>v+tol/A/T)continue;
                                XY m1=h.a+h.b*g+h.c*w, m2=prev.a+prev.b*g+prev.c*w;
                                double rms=sqrt((size2(m1)+size2(m2))*.5);
                                if(rms>.75)continue;
                                cnt[4]++;
                                fprintf(out,"%d,%d,%d,%d,%.14g,%.14g,%.6g,%.6g\n",
                                        i,k,j,l,g,w,rms,speed/(vesc*sqrt(g)*g));
                                if(cnt[4]>2000000){fclose(out);return 2;}
                            }
                            inside.push_back(h);
                        }
                    }
                }
            }
        }
    }
    fclose(out);
    return 0;
}

extern "C" int quad(const Obs *p,int n,const char *filename,count_t *cnt,double maxspan){
    return quad_range(p,n,filename,cnt,maxspan,0,n);
}
