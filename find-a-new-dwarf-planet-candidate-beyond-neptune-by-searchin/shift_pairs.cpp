// Digital tracking with two free endpoints and curvature from the observatory.
// wx, wy are the negative observer position in arcsec x au in the tangent plane.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <array>
using namespace std;
struct Seed {int x,y;};
constexpr int bad=-32768;

extern "C" int search(int n, const int16_t **m, const double *t, const double *wx,
    const double *wy, double step, double threshold, double need, int sign, const char *path){
    FILE *f=fopen(path,"w"); if(!f)return 1;
    fprintf(f,"a,b,ax,ay,bx,by,rho,total,s0,s1,s2,s3,s4,s5\n");
    vector<Seed> seed[6];
    // Estimate the stationary flux from the other visit. Veto strong fixed sources.
    vector<int16_t> filtered[6];
    for(int a=0;a<6;a++){
        filtered[a].resize(n*n,bad);
        const int start=a<3?3:0;
        for(int i=0;i<n*n;i++){
            if(m[a][i]==bad)continue;
            int s=0,c=0;
            for(int b=start;b<start+3;b++){
                if(m[b][i]!=bad){s+=m[b][i];c++;}
            }
            // Missing opposite-night sky does not on its own count as a transient.
            if(c<2||s>215*c)continue;
            filtered[a][i]=max(-1000,min(1800,int(m[a][i])-max(0,s/c)));
        }
        for(int y=3;y<n-3;y++) for(int x=3;x<n-3;x++){
            int i=y*n+x;
            int h=m[a][i];
            if(filtered[a][i]<100*threshold || h>16000) continue;
            bool peak=true;
            for(int dy=-2;dy<=2;dy++) for(int dx=-2;dx<=2;dx++){
                int j=i+dy*n+dx;
                if(m[a][j]>h || (m[a][j]==h && j<i)) peak=false;
            }
            if(peak)seed[a].push_back({x,y});
        }
        printf("frame %d seeds %zu\n",a,seed[a].size());fflush(stdout);
    }
    double dt=t[5]-t[0];
    double rx=sign*(wx[5]-wx[0])/dt, ry=sign*(wy[5]-wy[0])/dt;
    double ref=sqrt(rx*rx+ry*ry);
    long long total=0,plausible=0,scored=0,passed=0;
    for(int a=0;a<3;a++)for(int b=3;b<6;b++){
        double dq=1./(t[b]-t[a]);
        double u[6],ex[6],ey[6];
        for(int i=0;i<6;i++){
            u[i]=(t[i]-t[a])*dq;
            ex[i]=sign*((wx[i]-wx[a])-u[i]*(wx[b]-wx[a]))/step;
            ey[i]=sign*((wy[i]-wy[a])-u[i]*(wy[b]-wy[a]))/step;
        }
        total+=(long long)seed[a].size()*seed[b].size();
        for(auto p:seed[a])for(auto q:seed[b]){
            double vx=(q.x-p.x)*step*dq, vy=(q.y-p.y)*step*dq;
            double para=(vx*rx+vy*ry)/ref;
            if(para<.26||para>7.25)continue;
            double cross=(vx*ry-vy*rx)/ref;
            // Rough distance corrected for a mildly prograde projected velocity.
            double inv=min(1./27.,max(1./420.,para/(ref*.90)));
            // Enclose all acceptable transverse rates in nearby range bins.
            double test=min(1./26.,para/(ref*.72));
            double limit=209.5*test*sqrt(test)+.035;
            if(fabs(cross)>limit)continue;
            plausible++;
            double vals[6],sum=0,night=0;
            int valid=0,bright=0;bool fail=false;
            for(int i=0;i<6;i++){
                double x=p.x+u[i]*(q.x-p.x)+ex[i]*inv;
                double y=p.y+u[i]*(q.y-p.y)+ey[i]*inv;
                if(x<0||x>=n-1||y<0||y>=n-1){fail=true;break;}
                int ix=(int)x,iy=(int)y;
                const int16_t *s=&filtered[i][iy*n+ix];
                double z=0;
                if(s[0]!=bad&&s[1]!=bad&&s[n]!=bad&&s[n+1]!=bad){
                    double dx=x-ix,dy=y-iy;
                    z=.01*((s[0]*(1-dx)+s[1]*dx)*(1-dy)+(s[n]*(1-dx)+s[n+1]*dx)*dy);
                    valid++;
                    bright+=z>=2;
                }
                vals[i]=z;
                // No single extreme artifact can contribute more than eight.
                sum+=min(8.,z);
                if(i==2){night=sum;if(night<7.2){fail=true;break;}}
            }
            if(fail||valid<5||sum-night<7.2||bright<4)continue;
            scored++;
            double score=sum/sqrt((double)valid);
            if(score<need)continue;
            passed++;
            fprintf(f,"%d,%d,%d,%d,%d,%d,%.3f,%.4f",a,b,p.x,p.y,q.x,q.y,1/inv,score);
            for(double z:vals)fprintf(f,",%.4f",z);
            fprintf(f,"\n");
        }
    }
    fclose(f);
    printf("sign %d pairs %lld rate %lld supported %lld above %lld\n",
           sign,total,plausible,scored,passed);fflush(stdout);
    return 0;
}
