// Scan disconnected intervals directly. The sums at each trial phase only visit
// scheduled exposure blocks. No interpolation through gaps between visits.
#include <algorithm>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>

struct Pair { float a,b; };
struct Visit { int start; std::vector<Pair> z; };
struct Sum { double x=0,y=0; int n=0,nv=0,last=-1; };
struct Peak { double score=-1e20; int phase=0,n=0,nv=0; };
int main(){
    int n,inc,minimum,files;
    double low,high,step;
    if(scanf("%d %d %d %d %lf %lf %lf|",&n,&inc,&minimum,&files,&low,&high,&step)!=7||
       n<1||n>500||inc<1||low<100||high>4000||high<=low||step<1e-6||!std::isfinite(step))return 1;
    std::vector<Visit> visits(n);
    int edge=-1;
    for(auto &v:visits){
        int size;
        if(scanf("%d %d|",&v.start,&size)!=2||size<=0||size>12000||v.start<=edge||v.start>2000000)return 2;
        edge=v.start+size-1;
        v.z.resize(size);
        if(fread(v.z.data(),sizeof(Pair),size,stdin)!=size_t(size))return 3;
    }
    int trials=int(std::ceil(std::log(high/low)/step));
    if(trials>4000000)return 4;
    std::vector<Sum> sums(int(high/inc)+2);
    for(int it=0;it<=trials;it++){
        const double p=low*std::exp((double(it)/trials)*std::log(high/low));
        int bins=int(std::ceil(p/inc));
        std::fill_n(sums.begin(),bins,Sum{});
        for(int j=0;j<n;j++){
            const Visit &v=visits[j];
            int a=v.start, end=a+int(v.z.size());
            int first=int(std::floor((a-.5)/p));
            for(int k=first;k*p<end-.5;k++){
                const int start=int(std::floor(k*p+.5));
                const int lo=std::max(0,(a-start+inc-1)/inc);
                const int hi=std::min(bins,(end-start+inc-1)/inc);
                for(int b=lo;b<hi;b++){
                    const Pair &z=v.z[start+b*inc-a];
                    if(z.a<-50)continue;
                    auto &s=sums[b];
                    s.x+=z.a;s.y+=z.b;s.n++;
                    if(s.last!=j){s.nv++;s.last=j;}
                }
            }
        }
        Peak win[2];
        for(int i=0;i<bins;i++){
            auto &s=sums[i];
            if(s.n<minimum||s.nv<files)continue;
            double f=1/std::sqrt(s.n);
            double score[2]={f*std::min(s.x,s.y),-f*std::max(s.x,s.y)};
            for(int k=0;k<2;k++)if(score[k]>win[k].score)win[k]={score[k],i*inc,s.n,s.nv};
        }
        for(int s=0;s<2;s++){
            auto &x=win[s];
            if(x.n>0 && x.score>=2.0)std::printf("%.17g %d %d %.15g %d %d\n",p,x.phase,1-2*s,x.score,x.n,x.nv);
        }
    }
}
