// Constrain range by a two-sightline speed bound. At each intermediate
// exposure the constant-depth locus is a line segment. Enumerate nearby
// peaks from a spatial hash, then check the transverse residual with a
// conservative allowance for a nonzero range rate.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <unordered_map>
using namespace std;
struct Point { double t,x,y,ox,oy,oz,m; };
struct Field {
    int first,stop;
    Point site;
    unordered_map<long long,vector<int>> grid;
};
constexpr double step=32., AS=206264.80624709636, mu=.0002959122082855911*1.00134184;
inline int cell(double x){return int(floor(x/step));}
inline long long key(int x,int y){return (long long)x*65536+y;}
inline double sq(double x){return x*x;}
inline double dx(const Point &p){return p.ox-p.x*p.oz;}
inline double dy(const Point &p){return p.oy-p.y*p.oz;}
extern "C" int triplets(const Point *p,int n,const char *dest,int64_t *counts){
    FILE *f=fopen(dest,"w");
    if(!f)return 1;
    fprintf(f,"i,j,k,z,miss\n");
    vector<Field> epochs;
    for(int j=0;j<n;j++){
        if(j==0||p[j].t!=p[j-1].t)epochs.push_back(Field{j,j,p[j],{}});
        auto &g=epochs.back();
        g.stop=j+1;
        g.grid[key(cell(p[j].x),cell(p[j].y))].push_back(j);
    }
    for(int l=0;l<(int)epochs.size();l++){
        auto &a=epochs[l];
        for(int r=l+2;r<(int)epochs.size();r++){
            auto &c=epochs[r];
            double dt=c.site.t-a.site.t;
#ifdef VST_WINDOW
            if(dt<1.1||dt>160)continue;
#elif defined(OPPOSITION_PASS)
            if(dt<84||dt>160)continue;
#else
            if(dt<1.1||dt>65)continue;
#endif
            vector<int> mid;
            for(int m=l+1;m<r;m++)
                if(epochs[m].site.t-a.site.t>.43 && c.site.t-epochs[m].site.t>.43)
                    mid.push_back(m);
            if(mid.empty()) continue;
            for(int i=a.first;i<a.stop;i++)for(int k=c.first;k<c.stop;k++){
                auto &A=p[i];auto &C=p[k];
                counts[0]++;
                double x=C.x-A.x,y=C.y-A.y,w2=x*x+y*y;
                if(abs(A.m-C.m)>1.35 || w2<sq(1.1) || w2>sq(185*dt+1))continue;
                double dist=sqrt(w2);
                // Positions projected on the common tangent plane in au x arcsec.
                double OX=dx(C)-dx(A),OY=dy(C)-dy(A);
                double z=-(x*OX+y*OY)/w2;
                double cross=abs(x*OY-y*OX)/dist;
                double lo=27.,hi=410.;
                for(int zstep=0;zstep<3;zstep++){
                    double allowed=dt*sqrt(2*mu/lo)*AS*1.04+.6*hi;
                    if(cross>=allowed){hi=0;break;}
                    double width=sqrt(max(0.,sq(allowed)-sq(cross)))/dist;
                    lo=max(lo,z-width);
                    hi=min(hi,z+width);
                    if(lo>hi)break;
                }
                if(lo>hi || max(A.m,C.m)-10*log10(hi)>8.6)continue;
                counts[1]++;
                for(int m:mid){
                    auto &b=epochs[m];auto &B=b.site;
                    double h=(B.t-A.t)/dt,u=1-h;
                    double x0=A.x+h*x,y0=A.y+h*y;
                    double ex=u*dx(A)+h*dx(C)-B.ox+x0*B.oz;
                    double ey=u*dy(A)+h*dy(C)-B.oy+y0*B.oz;
                    double l1=1/(lo-B.oz),l2=1/(hi-B.oz);
                    double lx=x0+ex*l1,ly=y0+ey*l1,hx=x0+ex*l2,hy=y0+ey*l2;
                    double pad=.70+u*h*dt*sqrt(2*mu/lo)*dist*l1*1.13+.0001*dt*dt;
                    int xa=cell(min(lx,hx)-pad),xb=cell(max(lx,hx)+pad);
                    int ya=cell(min(ly,hy)-pad),yb=cell(max(ly,hy)+pad);
                    // Walk the longer axis by cell. Use the segment slope
                    // to restrict the cells searched along the other axis.
                    bool swapaxis=abs(lx-hx)<abs(ly-hy);
                    if(swapaxis){swap(xa,ya);swap(xb,yb);swap(lx,ly);swap(hx,hy);}
                    double slope=(hx==lx)?0:(hy-ly)/(hx-lx);
                    for(int cx=xa;cx<=xb;cx++){
                        double yy=ly+slope*((cx+.5)*step-lx);
                        double tol=abs(slope)*(.5*step+pad)+pad;
                        int left=max(ya,cell(yy-tol)),right=min(yb,cell(yy+tol));
                        for(int cy=left;cy<=right;cy++){
                            auto it=b.grid.find(swapaxis?key(cy,cx):key(cx,cy));
                            if(it==b.grid.end())continue;
                            for(int j:it->second){
                                const Point &P=p[j];
                                if(max(abs(P.m-A.m),abs(P.m-C.m))>1.35)continue;
                                double den=ex*ex+ey*ey;
                                double d=den>1.e-15?((P.x-x0)*ex+(P.y-y0)*ey)/den:l2;
                                d=clamp(d,l2,l1);
                                double sep=hypot(P.x-x0-d*ex,P.y-y0-d*ey);
                                if(sep>pad)continue;
                                double zz=1/d+B.oz;
                                if((A.m+P.m+C.m)/3-10*log10(zz)>8.2)continue;
                                fprintf(f,"%d,%d,%d,%.6f,%.6f\n",i,j,k,zz,sep);
                                counts[2]++;
                                if(counts[2]>=500000){fclose(f);return 2;}
                            }
                        }
                    }
                }
            }
        }
    }
    fclose(f);
    return 0;
}
