// Best standardized local event sum for each period and duration, for either sign.
// Binary input consists of five int32 counts, float32 profiles, then period/width pairs.
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <vector>
#include <cstdint>
using std::vector;
template <class T> bool recv(std::vector<T>& a){return fread(a.data(),sizeof(T),a.size(),stdin)==a.size();}
int main(){
 vector<int32_t> head(5);
 if(!recv(head))return 1;
 const int n=head[0],m=head[1],l=head[2],mincount=head[3],pmax=head[4];
 if(n<100||n>500000||m<1||m>20||l<1||l>3000000||mincount<3||pmax<2||pmax>10000)return 2;
 vector<vector<float>> z(m,vector<float>(n));
 vector<vector<int>> next(m,vector<int>(n+1,n));
 for(int j=0;j<m;j++){
  if(!recv(z[j]))return 3;
  for(int i=n-1;i>=0;i--)next[j][i]=z[j][i]!=0?i:next[j][i+1];
 }
 vector<double> rows(2*l);
 if(!recv(rows))return 4;
 vector<float> total(pmax);
 vector<int> cnt(pmax);
 vector<double> output(6*l);
 for(int k=0;k<l;k++){
  const double p=rows[2*k];const int j=int(rows[2*k+1]),bins=int(std::ceil(p));
  if(j<0||j>=m||p<2||bins>pmax)return 5;
  std::fill_n(total.begin(),bins,0);
  std::fill_n(cnt.begin(),bins,0);
  for(int cycle=0;;cycle++){
   int start=int(cycle*p+.5);
   if(start>=n)break;
   int stop=std::min(start+bins,n);
   if(next[j][start]>=stop)continue;
   const float* a=z[j].data()+start;
   for(int i=0;i<stop-start;i++){
    total[i]+=a[i];cnt[i]+=a[i]!=0;
   }
  }
  double best[2]={0,0};
  for(int i=0;i<bins;i++){
   if(cnt[i]<mincount)continue;
   double x=total[i]; int side=x<0;
   if(x*x>best[side]*cnt[i]){
    const int col=k*6+side*3;
    best[side]=x*x/cnt[i];
    output[col+1]=i;
    output[col+2]=cnt[i];
   }
  }
  output[6*k]=sqrt(best[0]);output[6*k+3]=sqrt(best[1]);
 }
 return fwrite(output.data(),sizeof(double),output.size(),stdout)==output.size()?0:6;
}
