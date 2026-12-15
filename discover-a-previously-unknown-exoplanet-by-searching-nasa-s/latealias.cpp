// Null trials of a bounded period correction. Each sector contributes a folded
// score and a count at each possible phase. Shift entire sectors as units.
#include <cstdint>
#include <cstdio>
#include <vector>
#include <cmath>
#include <algorithm>
using namespace std;
template<class T> bool get(vector<T>& v){
 return fread(v.data(), sizeof(T), v.size(), stdin)==v.size();
}
int main(){
 vector<int32_t> head(4);
 if(!get(head)) return 1;
 const int m=head[0],n=head[1],trials=head[2],slope=head[3];
 if(m<2||m>20||n<10||n>40000||trials<1||trials>200000||slope<1||slope>1000)return 2;
 vector<double> profile(m*n*2);
 vector<int32_t> phase(m*trials),delta(m*slope);
 if(!get(profile)||!get(phase)||!get(delta))return 3;
 for(int i:phase) if(i<0||i>=n)return 4;
 for(int i:delta) if(i<0||i>=n)return 5;
 vector<double> out(trials*2);
 vector<double> s(m),c(m);
 for(int i=0;i<trials;i++){
   double peak=-1e6;int best=-1;
   for(int t=0;t<slope;t++){
      double y=0,r=0;int cover=0;
      for(int j=0;j<m;j++){
          int b=phase[i*m+j]+delta[t*m+j]; if(b>=n)b-=n;
          int a=2*(j*n+b);
          y+=(s[j]=profile[a]);r+=(c[j]=profile[a+1]);cover+=(c[j]>0);
      }
      if(r<6||cover<2)continue;
      double score=y/sqrt(r);
      if(score<=peak)continue;
      for(int j=0;j<m;j++){
          double leave=(y-s[j])/sqrt(max(1.,r-c[j]));
          score=min(score,leave+1.6);
      }
      if(score>peak){peak=score;best=t;}
   }
   out[2*i]=peak;out[2*i+1]=best;
 }
 return fwrite(out.data(),sizeof(double),out.size(),stdout)==out.size()?0:6;
}
