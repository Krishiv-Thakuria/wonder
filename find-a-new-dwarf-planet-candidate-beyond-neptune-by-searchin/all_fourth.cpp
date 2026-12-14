// Search for a fourth epoch across all two-short-visit seeds.
// One coarse lookup per 12-day time slab and seed. Each measurement is
// entered into every cube-face cell it could reach within the search cone.
#include <algorithm>
#include <array>
#include <string>
#include <thread>
#include <cmath>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <limits>
#include <stdexcept>

using V=std::array<double,3>;
static inline double dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
static inline V mix(V a,V b,double f,double g){
    return {f*a[0]+g*b[0],f*a[1]+g*b[1],f*a[2]+g*b[2]};
}
constexpr double lo=48000,hi=61500,step=12,AS=206264.80624709636;
constexpr double mu=.0002959122082855911*1.00134184;
constexpr double c=299792.458*86400/149597870.7;
constexpr int bins=1125,N=64,plane=N*N;
struct Obs {V u,o; double t;};
struct Seed {V r,v; double epoch; V nights;};
static_assert(sizeof(Obs)==7*sizeof(double) && sizeof(Seed)==10*sizeof(double));
struct Ellipse {
    V r,v;
    double a,n,es,ec,scale,start;
    Ellipse(const Seed &s):r(s.r),v(s.v){
        double d=std::sqrt(dot(r,r));
        a=1./(2./d-dot(v,v)/mu);
        n=std::sqrt(mu/(a*a*a));
        es=dot(r,v)/std::sqrt(mu*a);
        ec=1-d/a;
        scale=a/d;
        start=s.epoch+d/c;
    }
    inline V at(double t) const{
        double h=t-start,M=n*h,E=M*scale;
        for(int k=0;k<5;++k){
            double si=std::sin(E),co=std::cos(E);
            E-=(E-es*(co-1)-ec*si-M)/(1+es*si-ec*co);
        }
        return mix(r,v,1-scale*(1-std::cos(E)),h-(E-std::sin(E))/n);
    }
};
inline int pixel(double u){
    return std::clamp(int((u+1.)*(N/2)),0,N-1);
}
inline int cell(int t,int face,int i,int j){
    return ((t*6+face)*N+i)*N+j;
}
// An angular displacement below 0.0085 rad changes any face coordinate
// by at most 0.022. Also index across face boundaries.
template<class Fun> inline void cells(const Obs &obs,Fun emit){
    if(!(obs.t>=lo&&obs.t<hi))return;
    int t=int((obs.t-lo)/step);
    const V &u=obs.u;
    for(int k=0;k<3;++k){
        double d=std::abs(u[k]);
        if(d<.56)continue;
        int face=2*k+(u[k]<0);
        double p=u[(k+1)%3]/d,q=u[(k+2)%3]/d;
        if(std::max(std::abs(p),std::abs(q))>1.022)continue;
        for(int i=pixel(p-.022);i<=pixel(p+.022);++i)
            for(int j=pixel(q-.022);j<=pixel(q+.022);++j)
                emit(cell(t,face,i,j));
    }
}
struct Grid {
    std::vector<Obs> obs;
    std::vector<uint32_t> offsets,idx;
    V earth[bins];
#ifdef SURVEY_WINDOW
    std::vector<uint32_t> next;
#endif
    Grid(const char *input){
        FILE *f=std::fopen(input,"rb");
        if(!f)throw std::runtime_error("input");
        uint64_t count=0;
        if(std::fread(&count,sizeof(count),1,f)!=1||!count||count>50000000)
            throw std::runtime_error("count");
        if(std::fread(earth,sizeof(V),bins,f)!=bins)throw std::runtime_error("earth");
        obs.resize(count);
        if(std::fread(obs.data(),sizeof(Obs),count,f)!=count)throw std::runtime_error("observations");
        std::fclose(f);
        offsets.assign(bins*6*plane+1,0);
        for(auto &x:obs)cells(x,[this](int k){++offsets[k];});
        for(size_t i=1;i<offsets.size();++i)offsets[i]+=offsets[i-1];
        idx.resize(offsets.back());
        for(uint32_t i=0;i<count;++i)cells(obs[i],[this,i](int k){idx[--offsets[k]]=i;});
#ifdef SURVEY_WINDOW
        // Many NSC detections come from one exposure. Sort each occupied
        // cell by timestamp to share its topocentric orbit calculation.
        next.resize(idx.size());
        for(size_t i=0;i+1<offsets.size();++i){
            auto lo=offsets[i],hi=offsets[i+1];
            if(hi==lo)continue;
            int axis=(i/plane)%6<2 ? 1 : 0;
            std::sort(idx.begin()+lo,idx.begin()+hi,[this,axis](uint32_t j,uint32_t k){
                if(obs[j].t!=obs[k].t)return obs[j].t<obs[k].t;
                return obs[j].u[axis]<obs[k].u[axis];
            });
            for(uint32_t j=lo;j<hi;){
                auto e=j+1;
                while(e<hi && obs[idx[e]].t==obs[idx[j]].t)++e;
                next[j]=e;
                j=e;
            }
        }
#endif
    }
    void test(const Seed &s,size_t seed,FILE *out,double limit,bool nearby,bool both=false)const{
        Ellipse f(s);
        for(int t=0;t<bins;++t){
            const double center=lo+(t+.5)*step;
#ifdef SURVEY_WINDOW
            // The NSC DR2 sample has no events outside these bins.
            // Input creation asserts this range before starting the search.
            if(center<55890||center>59010)continue;
            if(offsets[(t+1)*6*plane]==offsets[t*6*plane])continue;
#endif
            // Pad the gap cut by half a time slab. The final test uses
            // the original timestamp, including when windows overlap.
            double delta=std::min({std::abs(center-s.nights[0]),
                std::abs(center-s.nights[1]),std::abs(center-s.nights[2])});
            if(!both&&(nearby ? delta>146 : delta<134))continue;
            V body=f.at(center+.0008);
            if(!(dot(body,body)>400))continue;
            V v=mix(body,earth[t],1,-1);
            int k=std::abs(v[0])>std::abs(v[1])?0:1;
            if(std::abs(v[2])>std::abs(v[k]))k=2;
            double d=std::abs(v[k]);
            int id=cell(t,2*k+(v[k]<0),pixel(v[(k+1)%3]/d),pixel(v[(k+2)%3]/d));
            uint32_t end=offsets[id+1],begin=offsets[id];
            if(end==begin)continue;
            double scale=1/std::sqrt(dot(v,v));
            for(auto &x:v)x*=scale;
#ifdef SURVEY_WINDOW
            // Only W84 measurements go in this index. For a common
            // timestamp the direction is identical at every row. Bound one
            // Cartesian component first, then enforce the full vector cut.
            int axis=k==0?1:0;
            for(uint32_t l=begin;l<end;l=next[l]){
                uint32_t h=next[l];
                const Obs &a=obs[idx[l]];
                if(a.u[axis]>v[axis]+.008501||obs[idx[h-1]].u[axis]<v[axis]-.008501)continue;
                double gap=std::min({std::abs(a.t-s.nights[0]),std::abs(a.t-s.nights[1]),std::abs(a.t-s.nights[2])});
                if(gap<=.55)continue;
                V dir=mix(f.at(a.t+.0008),a.o,1,-1);
                double scale=1./std::sqrt(dot(dir,dir));
                for(auto &component:dir)component*=scale;
                double low=dir[axis]-limit/AS,high=dir[axis]+limit/AS;
                if(a.u[axis]>high||obs[idx[h-1]].u[axis]<low)continue;
                auto cmp=[this,axis](uint32_t i,double x){return obs[i].u[axis]<x;};
                uint32_t p=std::lower_bound(idx.begin()+l,idx.begin()+h,low,cmp)-idx.begin();
                for(;p<h&&obs[idx[p]].u[axis]<=high;++p){
                    const Obs &q=obs[idx[p]];
                    if(dot(q.u,v)<1-.0085*.0085/2)continue;
                    V diff=mix(dir,q.u,1,-1);
                    double sep=std::sqrt(dot(diff,diff))*AS;
                    if(sep<limit)std::fprintf(out,"%zu,%u,%.8f,%.9f\n",seed,idx[p],gap,sep);
                }
            }
#else
            for(uint32_t i=begin;i<end;++i){
                const Obs &q=obs[idx[i]];
                if(dot(q.u,v)<1-.0085*.0085/2)continue;
                double gap=std::min({std::abs(q.t-s.nights[0]),std::abs(q.t-s.nights[1]),std::abs(q.t-s.nights[2])});
                if(both ? gap<=.55 : (nearby ? (gap<=.55||gap>140) : gap<=140))continue;
                V dir=mix(f.at(q.t+.0008),q.o,1,-1);
                V diff=mix(dir,q.u,1/std::sqrt(dot(dir,dir)),-1);
                double sep=std::sqrt(dot(diff,diff))*AS;
                if(sep<limit)std::fprintf(out,"%zu,%u,%.8f,%.9f\n",seed,idx[i],gap,sep);
            }
#endif
        }
    }
};
int main(int argc,char **argv){
    if(argc<4||argc>8)return 1;
    bool nearby=argc>=6;
    bool both=nearby&&std::string(argv[5])=="both";
    if(nearby&&!both&&std::string(argv[5])!="near")return 1;
    double limit=argc>=5?std::atof(argv[4]):5.;
    if(!(limit>0&&limit<=60))return 4;
    Grid g(argv[1]);
    auto fp=std::fopen(argv[2],"rb");
    if(!fp)return 2;
    if(argc>=7){
        // Share the read-only sky grid. Every worker owns one contiguous
        // seed range, with original row numbering and a separate output.
        size_t jobs=std::stoul(argv[6]),start=argc>=8?std::stoul(argv[7]):0;
        if(!jobs||jobs>16)return 4;
        if(std::fseek(fp,0,SEEK_END))return 3;
        auto bytes=std::ftell(fp);
        if(bytes<=0||bytes%sizeof(Seed))return 3;
        size_t length=bytes/sizeof(Seed);
        if(start>length)return 4;
        std::rewind(fp);
        std::vector<Seed> seeds(length);
        if(std::fread(seeds.data(),sizeof(Seed),length,fp)!=length)return 3;
        std::fclose(fp);
        std::vector<std::thread> workers;
        std::vector<int> errors(jobs,0);
        for(size_t j=0;j<jobs;++j)workers.emplace_back([&,j](){
            size_t begin=start+(length-start)*j/jobs;
            size_t end=start+(length-start)*(j+1)/jobs;
            std::string path=std::string(argv[3])+"."+std::to_string(j);
            FILE *out=std::fopen(path.c_str(),"w");
            if(!out){errors[j]=2;return;}
            for(size_t k=begin;k<end;++k){
                g.test(seeds[k],k,out,limit,true,both);
                if((k-begin+1)%50000==0){
                    std::fflush(out);
                    std::fprintf(stderr,"worker %zu at %zu / %zu\n",j,k+1-begin,end-begin);
                }
            }
            int fail=std::ferror(out);
            if(std::fclose(out)||fail)errors[j]=3;
            std::fprintf(stderr,"worker %zu finished [%zu,%zu)\n",j,begin,end);
        });
        for(auto &w:workers)w.join();
        return *std::max_element(errors.begin(),errors.end());
    }
    auto out=std::fopen(argv[3],"w");
    if(!fp||!out)return 2;
    std::fprintf(out,"seed,row,gap,sep\n");
    Seed s;
    size_t n=0;
    while(std::fread(&s,sizeof(s),1,fp)==1){
        g.test(s,n++,out,limit,nearby,both);
        if(n%20000==0){std::fprintf(stderr,"processed %zu\n",n);std::fflush(out);}
    }
    if(std::ferror(fp)||std::ferror(out))return 3;
    std::fprintf(stderr,"done %zu\n",n);
    std::fclose(out); std::fclose(fp);
}
