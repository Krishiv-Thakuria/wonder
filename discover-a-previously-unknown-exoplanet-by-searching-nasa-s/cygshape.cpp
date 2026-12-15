// Fit a transit template simultaneously with a local quadratic, separately
// in raw and corrected flux. Missing cadences never get imputed or joined.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
using std::vector;
struct Visit {double t,a,b;};
struct Fit {double depth[2], linear[2], info, linear_info;};
// Kepler long-cadence variant of planeshape.cpp. Integrate the 18%-ramp
// template exactly over one exposure, preserving the same local baseline fits.
constexpr double exposure=.020434;
static double integral(double u) {
    if(u<=-.5)return 0;
    if(u<-.32)return (u+.5)*(u+.5)/.36;
    if(u<=.32)return u+.41;
    if(u<.5)return .82-(.5-u)*(.5-u)/.36;
    return .82;
}
static Fit fit(const vector<Visit>& phot,int i,int j,double mid,double d) {
    // u is in units of transit duration. Both ingress and egress span 18%.
    double s[5]={}, m[3]={}, y[2][4]={}, h=0;
    int l=0,r=0,body=0,core=0;
    for(int z=i;z<j;++z) {
        const auto &a=phot[z];
        const double u=(a.t-mid)/d,v=std::abs(u),h0=.5*exposure/d,t=(integral(u+h0)-integral(u-h0))/(2*h0);
        l+=u<-.6; r+=u>.6; body+=v<.5; core+=v<.22;
        const double uu=u*u;
        s[0]+=1;s[1]+=u;s[2]+=uu;s[3]+=u*uu;s[4]+=uu*uu;
        m[0]+=t;m[1]+=u*t;m[2]+=uu*t;h+=t*t;
        for(int k=0;k<2;++k){
            const double f=k?a.b:a.a;
            y[k][0]+=f;y[k][1]+=u*f;y[k][2]+=uu*f;y[k][3]+=t*f;
        }
    }
    const double n=d/exposure;
    if(std::min(l,r)<.87*n||body<.59*n||core<.20*n)return {};
    // Solve the 2-parameter projection, then remove the component
    // of the quadratic orthogonal to both constant and slope.
    const double det=s[0]*s[2]-s[1]*s[1];
    if(det<=0)return {};
    const double a=(s[2]*m[0]-s[1]*m[1])/det, b=(s[0]*m[1]-s[1]*m[0])/det;
    const double c=(s[2]*s[2]-s[1]*s[3])/det,e=(s[0]*s[3]-s[1]*s[2])/det;
    const double dot=m[2]-a*s[2]-b*s[3], denom=s[4]-c*s[2]-e*s[3];
    if(denom<=0)return {};
    Fit out{};
    out.linear_info=h-a*m[0]-b*m[1];
    out.info=out.linear_info-dot*dot/denom;
    if(out.info<.20*n)return {};
    for(int k=0;k<2;++k){
        const double* f=y[k];
        const double v=a*f[0]+b*f[1]-f[3];
        out.linear[k]=v/out.linear_info;
        out.depth[k]=(v+dot*(f[2]-c*f[0]-e*f[1])/denom)/out.info;
    }
    return out;
}
int main(){
    int n,w,g;
    if(scanf("%d %d %d|",&n,&w,&g)!=3||n<1||n>100000||w<1||w>32||g<1||g>100000)return 1;
    vector<Visit> data(n);
    vector<double> widths(w),times(g);
    if(fread(data.data(),sizeof(Visit),n,stdin)!=size_t(n)||
       fread(widths.data(),sizeof(double),w,stdin)!=size_t(w)||
       fread(times.data(),sizeof(double),g,stdin)!=size_t(g))return 2;
    for(double d:widths){
        if(d<.01||d>.8)return 3;
        int i=0,j=0;
        vector<Fit> result(g);
        for(int k=0;k<g;++k){
            const double x=times[k];
            while(i<n&&data[i].t<x-2.45*d)++i;
            while(j<n&&data[j].t<=x+2.45*d)++j;
            result[k]=fit(data,i,j,x,d);
        }
        if(fwrite(result.data(),sizeof(Fit),g,stdout)!=size_t(g))return 4;
    }
}
