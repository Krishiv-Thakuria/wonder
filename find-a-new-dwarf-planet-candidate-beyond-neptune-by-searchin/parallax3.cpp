// Three seasons supply six mean coordinates. Check instantaneous motion
// on all three visits before accepting a candidate for orbit fitting.
#include "survey_seasons.cpp"
struct Rate { XY u, obs; double dz, lever, scatter; };
static double cost(const Obs& x,const Rate& r,double t,XY h,XY v,double g,double w){
    double grav=.00029631*g*g*g;
    auto mid=fg(t,g,w);
    double z=mid.f+w*mid.g-x.oz*g;
    double df=-grav*t*(1.-1.5*w*t);
    double dg=1.-grav*t*t*(.5-w*t);
    XY velocity=((h-x.h)*df+(v-x.h*w)*dg-(r.obs-x.h*r.dz)*g)*(1./(24.*z));
    return size2(velocity-r.u)*r.lever*r.lever/(r.scatter*r.scatter);
}
extern "C" int triples(const Obs* p,const Rate* slopes,const int* year,const int* take,
                     int n,const char* file,count_t *cnt,double minr,double maxr,
                     double maxT,double Hlim,double loss){
    FILE* out=fopen(file,"w");
    if(!out)return 1;
    fprintf(out,"i,j,k,g,w,rel,loss,margin\n");
    double g0=1./maxr,g1=1./minr;
    for(int i=0;i<n;i++){
        if(!take[i])continue;
        auto &a=p[i];
        int first=i+1;
        while(first<n && year[first]==year[i])first++;
        if(first>=n)break;
        for(int k=first;k<n;k++){
            if(year[k]<year[i]+2)continue;
            auto &c=p[k];
            double T=c.t-a.t;
            if(T>maxT)break;
            if(T<370 || abs(c.m-a.m)>1.4)continue;
            cnt[0]++;
            XY dx=c.h-a.h, dq=c.b()-a.b();
            double endmag=min(c.m,a.m);
            double upper=min(g1,pow(10.,(Hlim+.70-endmag)/10.));
            if(upper<g0)continue;
            double inv=clamp(-dot(dx,dq)/max(1.,size2(dq)),g0,upper);
            double bound=1.17*vesc*upper*sqrt(upper);
            if(upper<g0 || size2(dx)<1. || size2(dx+dq*inv)>pow(3+bound*T*(A+mag(c.h)),2))continue;
            cnt[1]++;
            for(int j=first;j<k&&year[j]<year[k];j++){
                auto &b=p[j];
                double t=b.t-a.t;
                if(t<125. || T-t<125. || abs(a.m-b.m)>1.4 || abs(c.m-b.m)>1.4)continue;
                cnt[2]++;
                XY r=b.h-a.h-dx*(t/T),s=b.b()-a.b()-dq*(t/T);
                double g=clamp(-dot(r,s)/max(1.,size2(s)),g0,upper);
                double acc=.00029631*upper*upper*upper*T*T;
                double tol=1.8+bound*t*mag(b.h-c.h)+acc*(mag(dx)+upper*mag(dq)+mag(b.h-c.h));
                if(size2(r+s*g)>tol*tol)continue;
                cnt[3]++;
                double w=0,rel=0,dev=0;
                bool ok=true;
                XY vel{};
                for(int iter=0;iter<5;iter++){
                    auto end=fg(T,g,w);
                    auto m=residual(a,b,c,g,w,end);
                    double bb=size2(m.b),bc=dot(m.b,m.c),cc=size2(m.c);
                    double ab=dot(m.a,m.b),ac=dot(m.a,m.c);
                    double vmax=vesc*g*sqrt(g);
                    cc+=.16*.16/(vmax*vmax);
                    double det=bb*cc-bc*bc;
                    if(det<=0.){ok=false;break;}
                    g=(ac*bc-ab*cc)/det;
                    w=(-ac-bc*g)/cc;
                    if(g<.87*g0||g>1.22*upper||abs(w)>2.0*bound){ok=false;break;}
                    dev=mag(m.a+m.b*g+m.c*w);
                    vel=(dx*end.f+(c.b()-a.b()*end.f)*g)*(1./end.g)+c.h*w;
                    rel=(size2(vel)/(A*A)+w*w)/(vesc*vesc*g*g*g);
                }
                if(!ok||rel>1.15||g<g0||g>g1||dev>.90)continue;
                double middle=clamp(b.m,min(c.m,a.m),max(c.m,a.m));
                if(middle+10*log10(g)>Hlim)continue;
                cnt[4]++;
                XY h=a.h+a.b()*g;
                double chi=cost(a,slopes[i],0.,h,vel,g,w)+cost(b,slopes[j],t,h,vel,g,w)+cost(c,slopes[k],T,h,vel,g,w);
                if(chi>loss)continue;
                cnt[5]++;
                fprintf(out,"%d,%d,%d,%.14g,%.14g,%.7g,%.7g,%.7g\n",i,j,k,g,w,sqrt(rel),chi,dev);
                if(cnt[5]>120000){fclose(out);return 2;}
            }
        }
    }
    fclose(out);
    return 0;
}
