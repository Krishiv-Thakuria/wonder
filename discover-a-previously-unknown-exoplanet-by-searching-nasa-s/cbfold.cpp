// Fold two contrast arrays in time coordinates tied to the moving primary.
// Each array covers 1500 days at 0.02-day sampling.
#include <cstdio>
#include <algorithm>
#include <vector>
#include <cmath>
struct Sample {float a,b,q;};
struct Win {double score=-1.e20,p=0; int phase=0,n=0,nq=0;};
int main(){
    int id,inc,need;
    double lo,hi,duration;
    std::vector<Sample> x(75001);
    while(scanf("%d %d %d %lf %lf %lf|",&id,&inc,&need,&lo,&hi,&duration)==6){
        if(inc<1||need<2||lo<4||hi>500||lo>=hi||duration<.06||duration>1)return 1;
        if(fread(x.data(),sizeof(Sample),x.size(),stdin)!=x.size())return 2;
        const int steps=int(std::ceil(6000*std::log(hi/lo)/duration));
        for(int ii=0;ii<=steps;ii++){
            const double p=lo*std::exp(std::log(hi/lo)*ii/steps);
            Win best[2];
            const double period=p*50;
            for(int j=0;j<period;j+=inc){
                int n=0,nq=0,last=0;
                double a=0,b=0;
                for(int c=0;;c++){
                    const int i=int(j+c*period+.5);
                    if(i>=int(x.size()))break;
                    auto s=x[i];
                    if(!s.q)continue;
                    a+=s.a; b+=s.b; n++;
                    if(last!=int(s.q)){nq++;last=int(s.q);}
                }
                if(n<need||nq<3)continue;
                double w=1/std::sqrt(n);
                double z[]={std::min(a,b)*w,-std::max(a,b)*w};
                for(int sign=0;sign<2;sign++)if(z[sign]>best[sign].score)
                    best[sign]={z[sign],p,j,n,nq};
            }
            for(int s=0;s<2;s++)if(best[s].score>=2){
                auto v=best[s];
                printf("%d %d %.17g %.17g %d %.15g %d %d\n",id,1-2*s,v.p,100+.02*v.phase,v.phase,v.score,v.n,v.nq);
            }
        }
    }
}
