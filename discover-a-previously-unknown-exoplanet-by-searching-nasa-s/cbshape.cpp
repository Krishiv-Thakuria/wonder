// Project a moving-star transit template against an ordinary-time quadratic.
// Each row is an actual Kepler exposure in a single quarter, sorted by time.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
using std::vector;
struct Exposure {double t,x,speed,a,b;};
struct Window {double a,b,info,span;};
static Window measure(const vector<Exposure>& z,int i,int j,double x,double d) {
    if(j-i<12)return {};
    double s[5]={},m[3]={},y[2][4]={},h=0,near=1.e9,first=0,last=0;
    int left=0,right=0,n=0,early=0,late=0;
    const double origin=(z[i].t+z[j-1].t)/2;
    for(int k=i;k<j;k++){
        const auto &r=z[k];
        const double u=(r.t-origin)/d, v=(r.x-x)/d;
        const double w=std::min(1.,std::max(0.,(.5-std::abs(v))/.18));
        left+=v<-.6;right+=v>.6;
        if(w>0){
            if(!n)first=r.t;
            ++n; last=r.t;
            early+=v<0;late+=v>0;
            near=std::min(near,std::abs(v*d)/r.speed);
        }
        double b=u*u;
        s[0]++;s[1]+=u;s[2]+=b;s[3]+=b*u;s[4]+=b*b;
        m[0]+=w;m[1]+=w*u;m[2]+=w*b;h+=w*w;
        for(int l=0;l<2;l++){
            double f=l?r.b:r.a;
            y[l][0]+=f;y[l][1]+=u*f;y[l][2]+=b*f;y[l][3]+=w*f;
        }
    }
    if(near>.024||!early||!late||n<3||std::min(left,right)<4)return {};
    const double det=s[0]*s[2]-s[1]*s[1];
    if(det<=0)return {};
    const double a=(s[2]*m[0]-s[1]*m[1])/det,b=(s[0]*m[1]-s[1]*m[0])/det;
    const double c=(s[2]*s[2]-s[1]*s[3])/det,e=(s[0]*s[3]-s[1]*s[2])/det;
    const double dot=m[2]-a*s[2]-b*s[3],den=s[4]-c*s[2]-e*s[3];
    if(den<=0)return {};
    const double info=h-a*m[0]-b*m[1]-dot*dot/den;
    if(info<1.25)return {};
    auto depth=[&](const double *f){
        return (a*f[0]+b*f[1]-f[3]+dot*(f[2]-c*f[0]-e*f[1])/den)/info;
    };
    return {depth(y[0]),depth(y[1]),info,last-first};
}
int main(){
    int n,w,g;
    while(scanf("%d %d %d|",&n,&w,&g)==3){
        if(n<1||n>10000||w<1||w>15||g<1||g>20000)return 1;
        vector<Exposure> v(n);
        vector<double> widths(w),times(g);
        if(fread(v.data(),sizeof(Exposure),n,stdin)!=size_t(n)||
           fread(widths.data(),sizeof(double),w,stdin)!=size_t(w)||
           fread(times.data(),sizeof(double),g,stdin)!=size_t(g))return 2;
        for(double d:widths){
            if(d<.06||d>.60)return 3;
            int i=0,j=0;
            vector<Window> result(g);
            for(int k=0;k<g;k++){
                const double x=times[k];
                while(i<n&&v[i].x<x-2.45*d)++i;
                while(j<n&&v[j].x<=x+2.45*d)++j;
                result[k]=measure(v,i,j,x,d);
            }
            if(fwrite(result.data(),sizeof(Window),g,stdout)!=size_t(g))return 4;
        }
    }
}
