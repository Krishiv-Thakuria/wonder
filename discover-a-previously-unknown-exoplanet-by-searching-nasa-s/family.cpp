// Shift sector arrays together by width. Report the maximum decrement and increment.
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <vector>
#include <random>
#include <string>
#include <cstdint>
struct trial { double period; int row; };
int main(int argc,char** argv){
 const bool shared=(argc==2 && std::string(argv[1])=="--shared");
 int n,m,s,reps;unsigned seed;
 if(scanf("%d%d%d%d%u",&n,&m,&s,&reps,&seed)!=5||n<100||n>500000||m<1||m>10||s<1||s>110)return 1;
 std::vector<int> l(s),h(s);
 for(int i=0;i<s;i++)if(scanf("%d%d",&l[i],&h[i])!=2||l[i]<0||h[i]>n||l[i]>=h[i])return 2;
 // Optional mode uses the same fractional circular shift for all stars in a sector.
 std::vector<unsigned> ids(s);
 if(shared)for(auto &id:ids)if(scanf("%u",&id)!=1||id==0||id>5000)return 5;
 std::vector<std::vector<float>> orig(m,std::vector<float>(n));
 for(auto &v:orig)for(auto &x:v)if(scanf("%f",&x)!=1)return 3;
 std::vector<trial> grid;trial t;
 while(scanf("%lf%d",&t.period,&t.row)==2){
  if(t.row<0||t.row>=m||t.period<2||t.period>5000)return 4;
  grid.push_back(t);
 }
 std::mt19937 gen(seed);
 std::vector<float> totals(5001);std::vector<int> counts(5001);
 for(int rep=0;rep<=reps;rep++){
  auto z=orig;
  if(rep)for(int i=0;i<s;i++){
    int j=l[i]+std::uniform_int_distribution<int>(0,h[i]-l[i]-1)(gen);
    if(shared){
     std::mt19937 rng(482915U+ids[i]+8192U*unsigned(rep));
     j=l[i]+int((uint64_t(rng())*uint64_t(h[i]-l[i]))>>32);
    }
    for(auto &v:z)std::rotate(v.begin()+l[i],v.begin()+j,v.begin()+h[i]);
  }
  double best[2]={}; int which[2]={},phase[2]={},nevent[2]={};
  std::vector<std::vector<int>> next(m,std::vector<int>(n+1,n));
  for(int j=0;j<m;j++)for(int i=n-1;i>=0;i--)next[j][i]=z[j][i]!=0?i:next[j][i+1];
  for(int k=0;k<int(grid.size());k++){
    const double p=grid[k].period;const int j=grid[k].row,bins=int(std::ceil(p));
    std::fill_n(totals.begin(),bins,0);std::fill_n(counts.begin(),bins,0);
    for(double a=0;a<n;a+=p){
      int start=int(a+.5),len=std::min(bins,n-start);
      if(next[j][start]>=start+len)continue;
      const float *v=z[j].data()+start;
      for(int i=0;i<len;i++){totals[i]+=v[i];counts[i]+=(v[i]!=0);}
    }
    for(int i=0;i<bins;i++){
      if(counts[i]<8)continue;
      double q=totals[i];int side=q<0;
      if(q*q>best[side]*counts[i]){best[side]=q*q/counts[i];which[side]=k;phase[side]=i;nevent[side]=counts[i];}
    }
  }
  for(int j=0;j<2;j++)printf("%d %d %.6f %d %d %d\n",rep,j,sqrt(best[j]),which[j],phase[j],nevent[j]);
  fflush(stdout);
 }
}
