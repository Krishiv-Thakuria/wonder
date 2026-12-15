// Each seed pair fixes candidate epochs separated by an integer number
// of orbits. An observed predicted non-transit counts against the fit.
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <vector>
struct Z{float c,r;};
int main(){
 int n;
 double lo,hi;
 if(fread(&n,sizeof(n),1,stdin)!=1||n<1000||n>500000)return 1;
 if(fread(&lo,sizeof(lo),1,stdin)!=1||fread(&hi,sizeof(hi),1,stdin)!=1||lo<2500||hi>36001)return 2;
 std::vector<Z> a(n);
 if(fread(a.data(),sizeof(Z),n,stdin)!=(size_t)n)return 3;
 for(int sign:{1,-1}){
  int num;
  if(fread(&num,sizeof(num),1,stdin)!=1||num<0||num>100)return 4;
  std::vector<int> seeds(num);
  if(fread(seeds.data(),sizeof(int),num,stdin)!=(size_t)num)return 5;
  for(int i=0;i<num;i++)for(int j=0;j<i;j++){
    int l=seeds[j],r=seeds[i];
    if(l<0||l>=r||r>=n)return 6;
    int a0=std::max(1,int(std::ceil((r-l)/hi))),a1=int(std::floor((r-l)/lo));
    for(int h=a0;h<=a1;h++){
      double p=(r-l)/double(h);
      int count=0,both=0;
      double c=0,s=0,mc=0,ms=0;
      for(int e=-int((l+.5)/p);;e++){
        int ix=int(std::floor(l+e*p+.5));
        if(ix>=n)break;
        if(ix<0)continue;
        auto t=a[ix];if(t.c==0 && t.r==0)continue;
        double x=sign*t.c,y=sign*t.r;
        count++;both+=(x>0&&y>0);
        c+=x;s+=y;mc=std::max(mc,x);ms=std::max(ms,y);
      }
      if(count<3||both<3)continue;
      double score=std::min(c-mc,s-ms)/std::sqrt(count-1.);
      double out[]={double(sign),double(l),double(r),double(h),double(count),double(both),c/std::sqrt(count),s/std::sqrt(count),score};
      if(fwrite(out,sizeof(double),9,stdout)!=9)return 7;
    }
  }
 }
}
