// Integer shifts on narrow detector tiles for a first screen.
// All astrometric tests and planted-source checks use the full WCS tracks.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
extern "C" int search_grid(const float *value,const float *weight,int nt,int height,int width,
        int grid,const int *offset,int x0,int x1,int y0,int y1,float least,float *best,int *which) {
    if(nt<=0||nt>155||x0<0||x1>width||y0<0||y1>height||grid<1) return 1;
    const int plane=height*width;
    const int step=x1-x0;
    std::vector<float> s(step),w(step),n(step);
    for(int k=0;k<grid;k++) {
        const int *path=offset+2*nt*k;
        for(int y=y0;y<y1;y++) {
            std::fill(s.begin(),s.end(),0.0f);
            std::fill(w.begin(),w.end(),0.0f);
            std::fill(n.begin(),n.end(),0.0f);
            for(int j=0;j<nt;j++) {
                int yy=y+path[2*j+1],dx=path[2*j];
                if(yy<0||yy>=height) continue;
                const int start=std::max(0,-dx-x0),end=std::min(step,width-dx-x0);
                if(start>=end) continue;
                const int pos=j*plane+yy*width+x0+dx+start;
                for(int i=start;i<end;i++){
                    const float ww=weight[pos+i-start];
                    s[i]+=value[pos+i-start];
                    w[i]+=ww;
                    n[i]+=(ww>0.0f);
                }
            }
            for(int i=0;i<step;i++){
                int a=y*width+x0+i;
                if(n[i]<least||w[i]<=0.0f||s[i]<=0.0f) continue;
                const float v=s[i]*s[i]/w[i];
                if(v>best[a]){
                    best[a]=v;
                    which[a]=k;
                }
            }
        }
    }
    return 0;
}
