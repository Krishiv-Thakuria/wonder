// Scan signed sums of capped local event scores. Zero denotes missing coverage.
#include <cmath>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <random>
#include <cstdlib>
struct Peak{double value=0,p=0,e=0;int count=0;};
int main(int argc,char**argv){
 if(argc<3)return 1;
 const double dt=.020434;
 std::vector<float> z(100000);
 FILE* fp=std::fopen(argv[1],"rb"); if(!fp)return 2;
 int N=std::fread(z.data(),sizeof(float),z.size(),fp); std::fclose(fp);
 if(N!=int(std::round(1490/dt)))return 3;
 z.resize(N); auto orig=z;
 std::mt19937 rng(9573539);
 for(int it=0;it<=std::atoi(argv[2]);it++){
  if(it)for(int k=0;k<N;k+=1300){
   int len=std::min(1300,N-k);
   int shift=rng()%len;
   for(int i=0;i<len;i++)z[k+i]=orig[k+(i+shift)%len];
  }
  Peak dip,rise,near;
  for(double p=30/dt;p<160/dt;p*=std::exp(2.0/N)){
   int size=int(std::ceil(p));
   std::vector<float> total(size);
   std::vector<int> n(size);
   for(double a=0;a<N;a+=p){
    int start=int(a+.5),len=std::min(size,N-start);
    for(int j=0;j<len;j+=2){
     float v=z[start+j]; total[j]+=v; n[j]+=v!=0;
    }
   }
   for(int j=0;j<size;j+=2){
    if(n[j]<6)continue;
    double q=total[j]/std::sqrt(double(n[j]));
    double e=120+dt*j;
    if(q>dip.value)dip={q,p*dt,e,n[j]};
    if(-q>rise.value)rise={-q,p*dt,e,n[j]};
    if(std::abs(p*dt-108.066094)<.015 && std::abs(std::remainder(832.07833-e,p*dt))<.1 && q>near.value)near={q,p*dt,e,n[j]};
   }
  }
  printf("%d",it);
  for(auto s:{dip,rise,near})printf(",%.5f,%.8f,%.6f,%d",s.value,s.p,s.e,s.count);
  printf("\n");fflush(stdout);
 }
}
