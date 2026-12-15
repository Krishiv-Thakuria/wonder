// Three separate nights with a measured change of apparent velocity.
// Reuse the geometric bound and projection convention of survey_quad.
#include "survey_quad.cpp"
extern "C" int bend(const Obs *p,int n,const char *filename,count_t *cnt,double span) {
    auto f=fopen(filename,"w");
    if(!f)return 1;
    fprintf(f,"i,j,k,rmin,rmax,z,sag,span\n");
    for(int i=0;i<n-2;i++) {
        XY x=p[i].h, u=p[i].b();
        for(int k=i+2;k<n;k++) {
            double T=p[k].t-p[i].t;
            if(T>span)break;
            if(T<3.4)continue;
            cnt[0]++;
            XY d=p[k].h-x, e=p[k].b()-u;
            if(size2(d)<2.25||mag(d)>196*T+2.)continue;
            double lo,hi;
            if(!range(d,e,T,lo,hi))continue;
            hi=min(hi,1./28.);
            if(hi<lo)continue;
            cnt[1]++;
            double maxw=1.1*vesc*sqrt(hi)*hi;
            for(int j=i+1;j<k;j++){
                double t=p[j].t-p[i].t;
                if(t<.62||T-t<.62)continue;
                double m=t/T;
                XY r=p[j].h-(x+d*m);
                XY b=p[j].b()-(u+e*m);
                XY w=(p[j].h-p[k].h)*t;
                double g=clamp(-dot(r,b)/max(size2(b),1.e-15),lo,hi);
                if(mag(r+b*g)>1.32+maxw*mag(w))continue;
                cnt[2]++;
                if(mag(r)<.78)continue;
                double det=dot(b,b);
                if(det<1.e-14)continue;
                double width=(1.32+maxw*mag(w))/sqrt(det);
                double left=max(lo,g-width), right=min(hi,g+width);
                // Avoid missing a physically allowed distance between
                // samples by preserving the interval for numerical work.
                cnt[3]++;
                fprintf(f,"%d,%d,%d,%.10g,%.10g,%.10g,%.8g,%.8g\n",i,j,k,1./right,1./left,1./g,mag(r),T);
                if(cnt[3]>1000000){fclose(f);return 2;}
            }
        }
    }
    return fclose(f);
}
