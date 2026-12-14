// Two nearby nights at one end of the arc and two widely separated nights.
// For each member on the long side, use the short pair to bound 1/r.
// The intersections feed the perspective and acceleration model in profile().
#include "middle_pair.cpp"

extern "C" int edge_pair(const Obs* p,int n,const char *filename,count_t *cnt,
                         double short_max,double long_max,double tol_floor) {
    FILE* out=fopen(filename,"w");
    if(!out)return 1;
    fprintf(out,"i,j,k,l,g,w,rms,speed,edge\n");
    vector<Side> pool;
    for(int sgn:{1,-1}){
        auto idx=[=](int k){return sgn==1?k:n-1-k;};
        for(int aa=0;aa<n;aa++){
            int i=idx(aa);
            const auto& a=p[i];
            if((p[idx(n-1)].t-a.t)*sgn<360)break;
            for(int bb=aa+1;bb<n;bb++){
                int j=idx(bb);
                const auto& b=p[j];
                double dt=b.t-a.t;
                if(abs(dt)>short_max)break;
                if(abs(dt)<tol_floor)continue;
                cnt[0]++;
                XY d=b.h-a.h,e=b.b()-a.b();
                if(size2(d)<2.25||size2(d)>pow(abs(dt)*86+2.,2))continue;
                double low,high;
                if(!range(d,e,abs(dt),low,high))continue;
                high=min(high,1./51.);
                if(low>high)continue;
                cnt[1]++;
                double vmax=1.16*vesc*sqrt(high)*high,acc=.00029631*pow(high,3);
                pool.clear();
                for(int cc=bb+1;cc<n;cc++){
                    int l=idx(cc);
                    const auto& c=p[l];
                    double T=c.t-a.t;
                    if(abs(T)>long_max)break;
                    if(abs(c.t-b.t)<175.)continue;
                    cnt[2]++;
                    double lo,hi;
                    // Signed dt/T is positive for either side. In the error
                    // bound use absolute intervals, including on the reverse pass.
                    XY r=d-(c.h-a.h)*(dt/T),u=e-(c.b()-a.b())*(dt/T);
                    double nn=max(1.e-15,size2(u)),g=-dot(r,u)/nn;
                    double lim=1.25+abs(dt)*(vmax+1.4*acc*abs(T))*(mag(b.h-c.h)+1100.);
                    double slack=lim*lim-size2(r+u*g);
                    if(slack<0)continue;
                    double margin=sqrt(slack/nn);
                    lo=max(low,g-margin);hi=min(high,g+margin);
                    if(lo>hi)continue;
                    cnt[3]++;
                    for(auto& item:pool){
                        int k=item.idx;
                        if(abs(c.t-p[k].t)<175.)break;
                        if(item.hi<lo||hi<item.lo)continue;
                        cnt[4]++;
                        double depth=(max(lo,item.lo)+min(hi,item.hi))*.5,w,rms,v;
                        int h1=sgn==1?i:l,h2=sgn==1?j:k,h3=sgn==1?k:j,h4=sgn==1?l:i;
                        if(!profile(p[h1],p[h2],p[h3],p[h4],depth,w,rms,v))continue;
                        cnt[5]++;
                        fprintf(out,"%d,%d,%d,%d,%.14g,%.14g,%.7g,%.7g,%d\n",h1,h2,h3,h4,depth,w,rms,v,sgn);
                        if(cnt[5]>350000){fclose(out);return 2;}
                    }
                    pool.push_back({l,lo,hi});
                }
            }
        }
    }
    fclose(out);
    return 0;
}
