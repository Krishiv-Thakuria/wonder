// Stack quantized, weighted matched-filter samples. Kept separate from the
// floating-point photometry used to retest the selected image paths.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

extern "C" int stack_dense(const int16_t *data, int n, int h, int w,
             int nv, const int32_t *offset, int x0,int x1,int y0,int y1,
             int need, float *top,int32_t *id) {
    // The 173-frame path has its own 16-bit bounds checked by the caller.
    if(n<1 || (n>99 && n!=173) || h<1 || w<1 || nv<1 || need<1 || x0<0 || x1>w ||
       y0<0 || y1>h || x0>=x1 || y0>=y1) return 1;
    const int len=x1-x0, plane=h*w;
    std::vector<int16_t> s(len),q(len),hits(len);
    for(int k=0;k<nv;++k) {
        const int32_t *d=offset+2*n*k;
        for(int y=y0;y<y1;++y) {
            std::fill(s.begin(),s.end(),0);
            std::fill(q.begin(),q.end(),0);
            std::fill(hits.begin(),hits.end(),0);
            for(int j=0;j<n;++j) {
                int yy=y+d[2*j+1], xx=x0+d[2*j];
                if(yy<0 || yy>=h) continue;
                int a=std::max(0,-xx),b=std::min(len,w-xx);
                if(a>=b) continue;
                const int16_t *p=data+2*(j*plane+yy*w+xx+a);
                for(int i=a;i<b;++i) {
                    int16_t wt=p[2*(i-a)+1];
                    s[i]+=p[2*(i-a)];
                    q[i]+=wt;
                    hits[i]+=(wt>0);
                }
            }
            for(int i=0;i<len;++i) {
                if(s[i]<=0 || hits[i]<need || q[i]<=0) continue;
                int p=y*w+x0+i;
                float merit=float(s[i])*s[i]/q[i];
                if(merit>top[p]) {top[p]=merit;id[p]=k;}
            }
        }
    }
    return 0;
}
