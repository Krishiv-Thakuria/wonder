// A catalog rate supplies two correlated constraints at the anchor visit.
// Use the encoded pair for screening only. Refit individual detections next.
#include "survey_seasons.cpp"
extern "C" int hybrid(const Obs* p,int na,int n,const char *path,count_t* count,double span){
    auto file=fopen(path,"w");
    if(!file)return 1;
    fprintf(file,"i,j,k,l,g,w,rms,speed,anchor\n");
    vector<Pair> candidates;
    for(int h=0;h<na;h++){
        int i=2*h;
        auto &a=p[i],&b=p[i+1];
        candidates.clear();
        for(int j=2*na;j<n;j++){
            auto &c=p[j];
            double t=c.t-a.t;
            if(t>span)break;
            if(abs(t)>span||abs(t)<.52||abs(c.m-a.m)>1.22)continue;
            count[0]++;
            XY x=c.h-a.h;
            if(size2(x)>pow(156.*abs(t)+1.,2)||size2(x)<1.0)continue;
            double lo,hi;
            if(!range(x,c.b()-a.b(),abs(t),lo,hi))continue;
            hi=min(hi,1./30.);
            // Even the brightest admissible end should be worth checking.
            hi=min(hi,pow(10.,(6.6-min(a.m,c.m))*.1));
            if(lo>hi)continue;
            XY u=(b.h-a.h)-x*((b.t-a.t)/t);
            XY v=(b.b()-a.b())-(c.b()-a.b())*((b.t-a.t)/t);
            double lambda=clamp(-dot(u,v)/max(1.e-9,size2(v)),lo,hi);
            if(size2(u+v*lambda)>.86*.86)continue;
            count[1]++;
            for(auto &s:candidates){
                auto &d=p[s.last];
                double dt=c.t-d.t;
                if(dt<.55||abs(c.m-d.m)>1.2)continue;
                if(max(c.t,b.t)-min(a.t,d.t)<5.)continue;
                double l=max(lo,s.low),r=min(hi,s.high);
                if(r<l)continue;
                count[2]++;
                double l2,r2;
                if(!range(c.h-d.h,c.b()-d.b(),dt,l2,r2))continue;
                l=max(l,l2);r=min(r,r2);
                if(r<l)continue;
                count[3]++;
                array<int,4> k={i,i+1,s.last,j};
                if(c.t<a.t)k={s.last,j,i,i+1};
                else if(d.t<a.t)k={s.last,i,i+1,j};
                double g=(l+r)/2,w,rms,vrel;
                if(!profile(p[k[0]],p[k[1]],p[k[2]],p[k[3]],g,w,rms,vrel)||rms>.58)continue;
                count[4]++;
                fprintf(file,"%d,%d,%d,%d,%.14g,%.14g,%.7g,%.7g,%d\n",k[0],k[1],k[2],k[3],g,w,rms,vrel,h);
                if(count[4]>180000){fclose(file);return 2;}
            }
            candidates.push_back({j,lo,hi});
        }
    }
    return fclose(file);
}
