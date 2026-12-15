// Bound a common heliocentric distance with the two recent Rubin visits.
// Use either side of opposition, without a preference for prograde orbits.
#include "survey_seasons.cpp"
struct Roll { int i,j; double lo,hi; };
static vector<Roll> close_pairs(const Obs* p,int n){
    vector<Roll> result;
    for(int i=0;i<n;i++){
        const Obs& a=p[i];
        for(int j=i+1;j<n;++j){
            double dt=p[j].t-a.t;
            if(dt<.8)continue;
            if(dt>125.)break;
            if(abs(a.m-p[j].m)>1.25)continue;
            XY r=p[j].h-a.h;
            if(size2(r)<1.5*1.5||size2(r)>pow(91.*dt+1.,2))continue;
            double lo,hi;
            if(!range(r,p[j].b()-a.b(),dt,lo,hi))continue;
            hi=min(hi,1./52.);
            if(lo>hi)continue;
            result.push_back({i,j,lo,hi});
        }
    }
    return result;
}
extern "C" long long recent(const Obs* p,int n){return close_pairs(p,n).size();}
struct Sample {int k; double lo,hi;};
// A recent X05 pair, then two well-separated old W84 dates.
// Start the state at the earlier Rubin visit. The other Rubin date
// is forward in time, both archival measurements backward.
extern "C" int combine(const Obs* p,int n,int nr,int first,int last,
                       const char* path,count_t* cnt,double oldgap){
    auto pairs=close_pairs(p,nr);
    cnt[0]=pairs.size();
    auto out=fopen(path,"w");
    if(!out)return 1;
    fprintf(out,"i,j,k,l,g,w,rms,speed,pair\n");
    vector<Sample> pool;
    for(int j=first;j<min(last,(int)pairs.size());++j){
        auto ab=pairs[j];
        auto &a=p[ab.i],&b=p[ab.j];
        XY d=b.h-a.h,e=b.b()-a.b();
        double dt=b.t-a.t;
        double wmax=1.2*vesc*ab.hi*sqrt(ab.hi),acc=.00029631*pow(ab.hi,3);
        pool.clear();
        double mlo=max(a.m,b.m)-1.35,mhi=min(a.m,b.m)+1.35;
        for(int k=n-1;k>=nr;--k){
            auto& c=p[k];
            if(c.m<mlo||c.m>mhi)continue;
            double T=c.t-a.t;
            if(T>-360.)continue;
            ++cnt[1];
            XY r=d-(c.h-a.h)*(dt/T),u=e-(c.b()-a.b())*(dt/T);
            double den=max(1.e-13,size2(u)),g=-dot(r,u)/den;
            double limit=1.45+dt*(wmax+1.5*acc*abs(T))*(mag(b.h-c.h)+1400.);
            double slack=limit*limit-size2(r+u*g);
            if(slack<0)continue;
            double dig=sqrt(slack/den),lo=max(ab.lo,g-dig),hi=min(ab.hi,g+dig);
            if(lo>hi)continue;
            ++cnt[2];
            for(const auto& z:pool){
                const auto& h=p[z.k];
                if(h.t-c.t<oldgap)break;
                if(z.lo>hi||z.hi<lo||abs(c.m-h.m)>1.35)continue;
                ++cnt[3];
                double depth=.5*(max(z.lo,lo)+min(z.hi,hi)),w,err,v;
                if(!profile(a,b,h,c,depth,w,err,v))continue;
                ++cnt[4];
                fprintf(out,"%d,%d,%d,%d,%.14g,%.14g,%.7g,%.7g,%d\n",ab.i,ab.j,z.k,k,depth,w,err,v,j);
                if(cnt[4]>180000){fclose(out);return 2;}
            }
            pool.push_back({k,lo,hi});
        }
    }
    fclose(out);
    return 0;
}
