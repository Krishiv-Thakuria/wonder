// Accumulate local transit statistics at predicted centers across a regular grid.
// Inputs supply period intervals, origin, duration index and local event arrays.
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <vector>
int main(){
 int n,m;
 if(std::scanf("%d%d",&n,&m)!=2||n<100||n>500000||m<1||m>10)return 1;
 std::vector<std::vector<float>> y(m,std::vector<float>(n));
 for(auto &v:y)for(auto &x:v)if(std::scanf("%f",&x)!=1)return 2;
 double p;int j;
 while(std::scanf("%lf%d",&p,&j)==2){
  if(j<0||j>=m||p<2||p>5000)return 3;
  const auto &f=y[j];
  int l=int(std::ceil(p));
  std::vector<float> total(l);std::vector<int> count(l);
  for(double a=0;a<n;a+=p){
   int start=int(a+.5),k=std::min(l,n-start);
   for(int i=0;i<k;i++){
    float x=f[start+i];total[i]+=x;count[i]+=(x!=0);
   }
  }
  double best[2]={};int phase[2]={},events[2]={};
  for(int i=0;i<l;i++){
   if(count[i]<8)continue;
   double q=total[i]/std::sqrt(double(count[i]));int k=q<0;
   if(std::abs(q)>best[k]){best[k]=std::abs(q);phase[k]=i;events[k]=count[i];}
  }
  std::printf("%.6f %d %d %.6f %d %d\n",best[0],phase[0],events[0],best[1],phase[1],events[1]);
 }
}
