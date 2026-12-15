// Randomize each orbit's center while carrying all its timing alternatives together.
// The observed centers are the zeroth replicate and must reproduce the Python fit.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
using std::vector;
template<class T> bool get(vector<T>& x){return fread(x.data(),sizeof(T),x.size(),stdin)==x.size();}
int main(){
 vector<int32_t> shape(4);
 if(!get(shape))return 1;
 int n=shape[0],m=shape[1],k=shape[2],r=shape[3];
 if(n<1||n>300000||m<1||m>5000||k<1||k>400||r<1||r>65537)return 2;
 vector<double> value(n),ans(r,-100.),scale(k+1);
 vector<int32_t> lookup(k*m),offset(k*r);
 if(!get(value)||!get(lookup)||!get(offset))return 3;
 for(int j=1;j<=k;j++)scale[j]=1/std::sqrt(double(j));
 vector<double> sum(m),top(m);vector<int> count(m);
 for(int i=0;i<r;i++){
    std::fill(sum.begin(),sum.end(),0.);
    std::fill(top.begin(),top.end(),0.);
    std::fill(count.begin(),count.end(),0);
    for(int j=0;j<k;j++){
      int dx=offset[i*k+j];
      const int32_t *base=&lookup[j*m];
      for(int a=0;a<m;a++){
        int h=base[a]+dx;
        if(h<0||h>=n)continue;
        double y=value[h];
        sum[a]+=y;top[a]=std::max(top[a],y);count[a]+=(y!=0);
      }
    }
    for(int a=0;a<m;a++){
       int q=count[a];if(q<3)continue;
       ans[i]=std::max(ans[i],std::min(sum[a]*scale[q],(sum[a]-top[a])*scale[q-1]+1.4));
    }
 }
 return fwrite(ans.data(),8,ans.size(),stdout)==ans.size()?0:4;
}
