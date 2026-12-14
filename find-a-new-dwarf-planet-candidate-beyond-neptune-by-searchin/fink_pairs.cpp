// Speed and brightness screen for two Fink detections. Data layout follows
// fink_search.coord. Return endpoint indices, no assumed range or orbit.
#include <cmath>
#include <algorithm>
#include <cstdint>
struct Pos {double t,x,y,ox,oy,oz,m;};
extern "C" int64_t pair_index(const Pos* p,int n,int64_t *a,int64_t cap){
    constexpr double mu=.0002959122082855911*1.00134184,as=206264.80624709636;
    int64_t hits=0;
    for(int i=0;i<n;i++){
        const Pos &u=p[i];
        for(int k=i+1;k<n;k++){
            const Pos &v=p[k];
            double dt=v.t-u.t;
            if(dt<.55)continue;
            if(dt>70)break;
            if(std::abs(u.m-v.m)>1.11)continue;
            double x=v.x-u.x,y=v.y-u.y;
            double d2=x*x+y*y;
            if(d2<2.25||d2>dt*dt*190*190) continue;
            double ox=v.ox-v.x*v.oz-(u.ox-u.x*u.oz);
            double oy=v.oy-v.y*v.oz-(u.oy-u.y*u.oz);
            double d=std::sqrt(d2);
            double near=-(x*ox+y*oy)/d2;
            double loss=std::abs(x*oy-y*ox)/d;
            double lo=27,hi=420;
            for(int step=0;step<4;step++){
                double reach=1.055*dt*as*std::sqrt(2*mu/lo)+.65*hi;
                if(loss>=reach){hi=0;break;}
                double dr=std::sqrt(reach*reach-loss*loss)/d;
                lo=std::max(lo,near-dr);hi=std::min(hi,near+dr);
                if(lo>hi)break;
            }
            if(lo>hi||.5*(u.m+v.m)-10*std::log10(hi)>7.25)continue;
            if(hits>=cap)return -1;
            a[2*hits]=i;a[2*hits+1]=k;hits++;
        }
    }
    return hits;
}
