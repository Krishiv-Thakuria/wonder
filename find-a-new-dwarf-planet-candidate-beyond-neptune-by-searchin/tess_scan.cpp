// Evaluate translated time-binned image stacks and their reversed-motion controls.
#include <cmath>
#include <cstdint>
#include <vector>
#include <algorithm>
extern "C" int sweep(const float* flux,const float* weight,int nt,int ny,int nx,
                     const double* offsets,int npath,float* out) {
    if(nt<3 || nx<5 || ny<5 || npath<1) return 1;
    const int size=nx*ny;
    std::vector<float> sum(size),den(size),used(size);
    for(int path=0;path<npath;++path){
        std::fill(sum.begin(),sum.end(),0.f);
        std::fill(den.begin(),den.end(),0.f);
        std::fill(used.begin(),used.end(),0.f);
        for(int j=0;j<nt;++j){
            const double* q=offsets+2*(nt*path+j);
            int dx=std::floor(q[0]),dy=std::floor(q[1]);
            float sx=q[0]-dx,sy=q[1]-dy;
            const float a=(1-sx)*(1-sy),b=sx*(1-sy),c=(1-sx)*sy,d=sx*sy;
            const int lo=std::max(0,2-dx),hi=std::min(nx,nx-3-dx);
            for(int y=std::max(0,2-dy);y<std::min(ny,ny-3-dy);++y){
                if(lo>=hi) continue;
                int p0=j*size+(y+dy)*nx+lo+dx;
                const float *s=flux+p0,*v=weight+p0;
                int start=y*nx+lo;
                for(int i=0;i<hi-lo;++i){
                    sum[start+i]+=a*s[i]+b*s[i+1]+c*s[i+nx]+d*s[i+nx+1];
                    den[start+i]+=a*v[i]+b*v[i+1]+c*v[i+nx]+d*v[i+nx+1];
                    used[start+i]+=1.f;
                }
            }
        }
        float* z=out+path*size;
        for(int i=0;i<size;++i) z[i]=used[i]>=nt*.8f && den[i]>0.f ?
            sum[i]/std::sqrt(den[i]):0.f;
    }
    return 0;
}
