// Search a band using trial transit centers in uniform time. A precomputed
// map applies a timing offset before looking up two flux contrasts.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>
struct Entry {float pdc,sap,q;};
struct Best {double score=-1e20,p=0,e=0; int n=0;};
int main(){
 int n,m;
 if(scanf("%d %d|",&n,&m)!=2||n!=150001||m!=5)return 1;
 std::vector<std::vector<Entry>> grid(m,std::vector<Entry>(n));
 for(auto &g:grid)if(fread(g.data(),sizeof(Entry),n,stdin)!=(size_t)n)return 2;
 int b,inc,nb; double width;
 while(scanf("%d %d %lf %d|",&b,&inc,&width,&nb)==4){
   if(b<0||b>=m||inc<1||nb<1||nb>12)return 3;
   std::vector<int> map(n);
   if(fread(map.data(),sizeof(int),n,stdin)!=(size_t)n)return 4;
   std::vector<Entry> a(n);
   for(int i=0;i<n;i++)a[i]=grid[b].at(map[i]);
   for(int id=0;id<nb;id++){
     double lo,hi;
     if(scanf("%lf %lf",&lo,&hi)!=2||lo<.39||hi>141||hi<=lo)return 5;
     // Across 1500 days, the drift from any trial to the nearest
     // frequency is no larger than 1/8 of a duration.
     int np=std::max(1,int(std::ceil(6000*(hi/lo-1)/width)));
     Best best[2];
     if(lo>width*4){
       for(int k=0;k<=np;k++){
         double p=1./(1./lo+(1./hi-1./lo)*(double(k)/np));
         for(int ep=0;ep<p*100;ep+=inc){
           double c=0,r=0;int count=0,last=0,nq=0;
           for(int z=0;;z++){
             int ix=int(ep+p*z*100.+.5);
             if(ix>=n)break;
             auto v=a[ix];
             if(v.q==0)continue;
             nq+=v.q!=last;
             last=int(v.q);
             c+=v.pdc;r+=v.sap;count++;
           }
           if(count<5||nq<3)continue;
           double inv=1./std::sqrt(count);
           double vals[]={std::min(c,r)*inv,-std::max(c,r)*inv};
           for(int sign=0;sign<2;sign++)if(vals[sign]>best[sign].score)
             best[sign]={vals[sign],p,ep*.01+100,count};
         }
       }
     }
     for(auto v:best)printf("%.17g %.17g %.17g %d\n",v.score,v.p,v.e,v.n);
   }
 }
}
