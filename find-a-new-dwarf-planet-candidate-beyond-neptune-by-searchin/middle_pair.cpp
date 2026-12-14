// A single sighting on each side of a two-night pair. The bracket on
// each side comes from eliminating the unknown transverse velocity.
// The final four-position screen uses the same conventions as survey_seasons.
#include "survey_seasons.cpp"
struct Side {int idx;double lo,hi;};

// Transfer the constraint from a,b to another date c, forward or
// backward. The dot product gives an interval of feasible inverse depth.
// This is an approximate screen, with curvature and perspective margins.
static bool window(const Obs& a,const Obs& b,const Obs& c,double dt,
                   XY d,XY e,double low,double high,double vmax,double acc,
                   double &g1,double &g2){
    double T=c.t-a.t;
    double f=dt/T;
    XY p=d-(c.h-a.h)*f,q=e-(c.b()-a.b())*f;
    double nn=max(1.e-15,size2(q));
    double g=-dot(p,q)/nn;
    double limit=1.35+dt*(vmax+1.4*acc*abs(T))*(mag(b.h-c.h)+1100.);
    double slack=limit*limit-size2(p+q*g);
    if(slack<0)return false;
    double margin=sqrt(slack/nn);
    g1=max(low,g-margin);g2=min(high,g+margin);
    return g1<=g2;
}

extern "C" int bridge(const Obs *p,int n,const char *filename,count_t *cnt,double maxspan){
    auto out=fopen(filename,"w");
    if(!out)return 1;
    fprintf(out,"i,j,k,l,g,w,rms,speed\n");
    vector<Side> earlier;
    for(int j=0;j<n;j++){
        const auto& a=p[j];
        auto cmp=[](const Obs &s,double t){return s.t<t;};
        int left=lower_bound(p,p+j,a.t-1250,cmp)-p;
        int right=lower_bound(p,p+j,a.t-180,cmp)-p;
        if(right<=left)continue;
        for(int k=j+1;k<n;k++){
            const auto& b=p[k];
            double dt=b.t-a.t;
            if(dt>120 || b.t+180>p[n-1].t)break;
            if(dt<1.45||abs(a.m-b.m)>1.15)continue;
            cnt[0]++;
            XY d=b.h-a.h,e=b.b()-a.b();
            if(size2(d)<4 || size2(d)>pow(dt*87+1.,2))continue;
            double low,high;
            if(!range(d,e,dt,low,high))continue;
            high=min(high,1./50);
            if(low>high)continue;
            cnt[1]++;
            double vmax=1.16*vesc*sqrt(high)*high,acc=.00029631*pow(high,3);
            earlier.clear();
            for(int i=left;i<right;i++){
                if(abs(p[i].m-a.m)>1.15||abs(p[i].m-b.m)>1.15)continue;
                cnt[2]++;
                double lo,hi;
                if(window(a,b,p[i],dt,d,e,low,high,vmax,acc,lo,hi))
                    earlier.push_back({i,lo,hi});
            }
            cnt[3]+=earlier.size();
            if(earlier.empty())continue;
            int from=lower_bound(p+k,p+n,b.t+180,cmp)-p;
            for(int l=from;l<n;l++){
                if(p[l].t-b.t>1250 || p[l].t-p[earlier.back().idx].t>maxspan)break;
                if(abs(p[l].m-a.m)>1.15||abs(p[l].m-b.m)>1.15)continue;
                cnt[4]++;
                double lo,hi;
                if(!window(a,b,p[l],dt,d,e,low,high,vmax,acc,lo,hi))continue;
                cnt[5]++;
                for(auto& t:earlier){
                    int i=t.idx;
                    if(t.hi<lo||hi<t.lo||p[l].t-p[i].t>maxspan||abs(p[l].m-p[i].m)>1.15)continue;
                    cnt[6]++;
                    double g=.5*(max(lo,t.lo)+min(hi,t.hi)),w,rms,v;
                    if(!profile(p[i],a,b,p[l],g,w,rms,v))continue;
                    cnt[7]++;
                    fprintf(out,"%d,%d,%d,%d,%.14g,%.14g,%.7g,%.7g\n",i,j,k,l,g,w,rms,v);
                    if(cnt[7]>150000){fclose(out);return 2;}
                }
            }
        }
    }
    fclose(out);
    return 0;
}
