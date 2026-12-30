// Fast folding after Staelin (1969). The input is a pair (sum of standardized
// flux deficits, number of usable cadences) per four-minute bin. For each base
// period p, pad to m rows (a power of two). Trial d drifts by d bins over
// m-1 rotations. The two halves have the same internal drift floor(d/2).
#include <algorithm>
#include <cmath>
#include <vector>
struct Bin {
    float sum, n;
    Bin operator+(const Bin& b) const {return {sum+b.sum, n+b.n};}
};
extern "C" void search(const Bin* x, int n, int p0, int p1, double* result) {
    std::vector<Bin> buf1,buf2;
    for(int p=p0;p<=p1;p++) {
        int m=2;
        while(m*p<n) m*=2;
        buf1.resize(m*p); buf2.resize(m*p);
        std::copy(x,x+n,buf1.begin());
        std::fill(buf1.begin()+n,buf1.end(),Bin{0,0});
        Bin *a=buf1.data(),*b=buf2.data();
        for(int len=2;len<=m;len*=2) {
            int half=len/2;
            for(int r=0;r<m;r+=len) {
                for(int d=0;d<len;d++) {
                    int shift=((d+1)/2)%p;
                    const Bin* u=a+(r+d/2)*p;
                    const Bin* v=u+half*p;
                    Bin* w=b+(r+d)*p;
                    for(int j=0;j<p-shift;j++) w[j]=u[j]+v[j+shift];
                    for(int j=p-shift;j<p;j++) w[j]=u[j]+v[j+shift-p];
                }
            }
            std::swap(a,b);
        }
        double* best=result+(p-p0)*10;
        float bound[2]={0,0};
        float need=std::max(6.f,0.85f*float(n)/p);
        for(int d=0;d<m;d++) {
            const Bin* f=a+d*p;
            for(int j=0;j<p;j++) {
                Bin q=f[j];
                for(int k=1;k<=4;k*=2) {
                    if(k==2) q=q+f[(j+1)%p];
                    if(k==4) q=q+f[(j+2)%p]+f[(j+3)%p];
                    if(q.n<k*need) continue;
                    int side=q.sum<0;
                    if(q.sum*q.sum<=bound[side]*q.n) continue;
                    bound[side]=q.sum*q.sum/q.n;
                    double* out=best+5*side;
                    out[0]=std::sqrt(bound[side]);
                    out[1]=p+double(d)/(m-1);
                    out[2]=j; out[3]=k; out[4]=q.n;
                }
            }
        }
    }
}
