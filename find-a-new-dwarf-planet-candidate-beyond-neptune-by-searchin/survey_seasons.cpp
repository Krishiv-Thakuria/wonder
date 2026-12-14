// Two visits in each of two windows, without assuming a plane of motion.
// The same Obs layout is used as in survey_quad. Angles in arcseconds.
#include "survey_quad.cpp"

struct Pair {
    int last;
    double low, high;
};
struct TimeData {double f,g;};
static TimeData fg(double t,double inv,double w){
    double k=.00029631*inv*inv*inv*t*t;
    return {1-.5*k*(1-w*t), t*(1-k*(1./6.-w*t*.25))};
}

static Hit residual(const Obs& a,const Obs& b,const Obs& c,
                    double inv,double w,TimeData end){
    auto mid=fg(b.t-a.t,inv,w);
    double r=mid.g/end.g;
    XY A=(b.h-a.h)*mid.f-(c.h-a.h)*(r*end.f);
    XY B=(b.b()-a.b()*mid.f)-(c.b()-a.b()*end.f)*r;
    XY C=(b.h-c.h)*mid.g;
    return {0,A,B,C};
}

static bool profile(const Obs& a,const Obs& b,const Obs& c,const Obs& d,
                    double& inv,double& w,double& rms,double& relative){
    double dt=d.t-a.t;
    w=0.;
    for(int iter=0;iter<4;++iter){
        auto end=fg(dt,inv,w);
        auto u=residual(a,b,d,inv,w,end),v=residual(a,c,d,inv,w,end);
        double bb=size2(u.b)+size2(v.b), cc=size2(u.c)+size2(v.c);
        double bc=dot(u.b,u.c)+dot(v.b,v.c);
        double ab=dot(u.a,u.b)+dot(v.a,v.b), ac=dot(u.a,u.c)+dot(v.a,v.c);
        double maxw=vesc*sqrt(inv)*inv;
        double reg=.11*.11/(maxw*maxw);
        cc+=reg;
        double det=bb*cc-bc*bc;
        if(det<=0)return false;
        inv=(ac*bc-ab*cc)/det;
        if(inv<1./2000||inv>1./49.)return false;
        w=(-ac-bc*inv)/cc;
        if(abs(w)>maxw*1.5)return false;
        rms=sqrt(.5*(size2(u.a+u.b*inv+u.c*w)+size2(v.a+v.b*inv+v.c*w)));
        if(rms>(iter==0?1.8:.85))return false;
        if(iter==3){
            XY vel=((d.h-a.h)*end.f+(d.b()-a.b()*end.f)*inv)*(1./end.g)+d.h*w;
            relative=sqrt(size2(vel)/(A*A)+w*w)/(vesc*sqrt(inv)*inv);
            if(relative>1.06||inv>1./54.||inv<1./1800.)return false;
        }
    }
    return true;
}

extern "C" int seasons(const Obs *p,int n,const char *filename,count_t *cnt,double maxspan){
    vector<vector<Pair>> near(n);
    auto out=fopen(filename,"w");
    if(!out)return 1;
    fprintf(out,"i,j,k,l,g,w,rms,speed\n");
    vector<int> active;
    // Pre-screen pairs separately, then intersect their feasible depth ranges.
    for(int i=0;i<n;i++){
        auto& a=p[i];
        XY x=a.h,u=a.b();
        for(int j=i+1;j<n;j++){
            double dt=p[j].t-a.t;
            if(dt>105.)break;
            if(dt<2.||abs(a.m-p[j].m)>1.15)continue;
            cnt[0]++;
            XY d=p[j].h-x;
            if(size2(d)>pow(dt*87+1,2)||size2(d)<4)continue;
            double lo,hi;
            if(!range(d,p[j].b()-u,dt,lo,hi))continue;
            if(lo>1./50.)continue;
            near[i].push_back({j,lo,min(hi,1./50.)});
            cnt[1]++;
        }
        if(!near[i].empty())active.push_back(i);
    }
    for(int i:active){
        auto& a=p[i];
        XY x=a.h, u=a.b();
        for(auto& ab:near[i]){
            int j=ab.last;
            auto& b=p[j];
            double dt=b.t-a.t;
            XY d=b.h-x,e=b.b()-u;
            double maxw=1.12*vesc*sqrt(ab.high)*ab.high;
            double kgrav=.00029631*pow(ab.high,3);
            auto from=lower_bound(active.begin(),active.end(),b.t+140.,
                  [=](int k,double t){return p[k].t<t;});
            for(auto it=from;it!=active.end();++it){
                int k=*it;
                auto& c=p[k];
                double T=c.t-a.t;
                if(T>maxspan)break;
                if(abs(c.m-a.m)>1.15||abs(c.m-b.m)>1.15)continue;
                cnt[2]++;
                // Sightings a,b,c must admit one bounded depth and speed.
                double f=dt/T;
                XY h=d-(c.h-x)*f;
                XY z=e-(c.b()-u)*f;
                double denom=max(1.e-12,size2(z));
                double g=clamp(-dot(h,z)/denom,ab.low,ab.high);
                double hmax=dt*(maxw+1.15*kgrav*T);
                double limit=1.5+hmax*(mag(b.h-c.h)+900.);
                if(size2(h+z*g)>limit*limit)continue;
                cnt[3]++;
                for(auto& cd:near[k]){
                    int l=cd.last;
                    auto& last=p[l];
                    if(last.t-a.t>maxspan)break;
                    if(abs(last.m-a.m)>1.15||abs(last.m-b.m)>1.15)continue;
                    double frac=1.1*maxw*(last.t-a.t);
                    if(ab.high*(1+frac)<cd.low||ab.low*(1-frac)>cd.high)continue;
                    double gg=g,w,err,v;
                    cnt[4]++;
                    if(!profile(a,b,c,last,gg,w,err,v))continue;
                    cnt[5]++;
                    fprintf(out,"%d,%d,%d,%d,%.13g,%.13g,%.7g,%.7g\n",i,j,k,l,gg,w,err,v);
                    if(cnt[5]>100000){fclose(out);return 2;}
                }
            }
        }
    }
    fclose(out);
    return 0;
}
