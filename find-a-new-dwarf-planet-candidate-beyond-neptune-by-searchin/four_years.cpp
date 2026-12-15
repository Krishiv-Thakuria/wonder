// One position per year. A first-last pair bounds the inverse distance.
// Project each middle observation onto its allowed distance interval
// before matching two distinct interior years and profiling the orbit.
#include "survey_seasons.cpp"
struct Slice {int j; double lo,hi,g;};
extern "C" int years4(const Obs* p,const int *year,int n,const char *filename,
                     count_t *cnt,double minr,double maxr,double maxT){
    FILE *file=fopen(filename,"w");
    if(!file)return 1;
    fprintf(file,"i,j,k,l,g,w,rms,speed\n");
    double g0=1./maxr,g1=1./minr;
    vector<Slice> inside;
    for(int i=0;i<n;i++){
        const Obs &a=p[i];
        int start=i+1;
        while(start<n&&year[start]==year[i])start++;
        if(start==n||year[n-1]<year[i]+3)break;
        int end=start;
        while(end<n&&year[end]<year[i]+3)end++;
        int last=0;
        for(int l=end;l<n;l++){
            auto &d=p[l];
            double T=d.t-a.t;
            if(T>maxT)break;
            if(l==end||year[l]!=year[l-1])last=l;
            cnt[0]++;
            if(T<720||abs(a.m-d.m)>1.05)continue;
            XY dx=d.h-a.h,dq=d.b()-a.b();
            double o2=size2(dq);
            if(size2(dx)<4||o2<1.)continue;
            double overlap=clamp(-dot(dx,dq)/o2,g0,g1);
            double wl=1.14*vesc*g1*sqrt(g1);
            if(size2(dx+dq*overlap)>pow(2.+wl*T*(A+mag(d.h)),2))continue;
            cnt[1]++;
            double maxw=1.12*vesc*sqrt(g1)*g1;
            inside.clear();
            for(int j=start;j<last;j++){
                const auto &b=p[j];
                if(abs(b.m-a.m)>1.05||abs(b.m-d.m)>1.05)continue;
                double t=b.t-a.t;
                if(t<145.||T-t<145.)continue;
                cnt[2]++;
                XY r=b.h-a.h-dx*(t/T);
                XY s=b.b()-a.b()-dq*(t/T);
                double s2=size2(s);
                if(s2<1.)continue;
                double g=-dot(r,s)/s2, clampg=clamp(g,g0,g1);
                double dist=mag(b.h-d.h);
                // Bound the perspective and solar acceleration terms.
                double gap=2.0+maxw*t*dist+.00029631*g1*g1*g1*T*T*(mag(dx)+g1*mag(dq)+dist);
                if(size2(r+s*clampg)>gap*gap)continue;
                double spread=gap/sqrt(s2);
                double low=max(g0,g-spread),high=min(g1,g+spread);
                if(high<low)continue;
                if(size2(dx+dq*clamp(overlap,low,high))>
                    pow(2.+1.14*vesc*high*sqrt(high)*T*(A+mag(d.h)),2))continue;
                cnt[3]++;
                for(auto &v:inside){
                    if(year[v.j]==year[j]||b.t-p[v.j].t<145.||abs(p[v.j].m-b.m)>1.05)continue;
                    double lower=max(low,v.lo),upper=min(high,v.hi);
                    if(lower>upper)continue;
                    cnt[4]++;
                    double inv=clamp(.5*(v.g+clampg),lower,upper),w,rms,rel;
                    if(!profile(a,p[v.j],b,d,inv,w,rms,rel)||inv<g0||inv>g1||rms>.64)continue;
                    cnt[5]++;
                    fprintf(file,"%d,%d,%d,%d,%.14g,%.14g,%.7g,%.7g\n",
                        i,v.j,j,l,inv,w,rms,rel);
                    if(cnt[5]>360000){fclose(file);return 2;}
                }
                inside.push_back({j,low,high,clampg});
            }
        }
    }
    fclose(file);
    return 0;
}
