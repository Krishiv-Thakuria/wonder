// Fold each star only once per period and rank both signs of the weighted box.
#include <cstdio>
#include <vector>
#include <cmath>
#include <algorithm>
int main(){
 std::vector<double> t,y,w;
 double a,b,c;
 while(std::scanf("%lf%lf%lf",&a,&b,&c)==3){
  t.push_back(a);y.push_back(b/(c*c));w.push_back(1/(c*c));
 }
 if(t.size()<1000||!std::is_sorted(t.begin(),t.end()))return 2;
 double t0=t.front(),span=t.back()-t0,W=0,Y=0;
 for(size_t i=0;i<t.size();i++){t[i]-=t0;W+=w[i];Y+=y[i];}
 for(double p=.7;p<30;p*=std::exp(.013/span)){
  int m=int(std::ceil(p*180)); double u=m/p;
  double A[6600]={},B[6600]={};
  for(size_t i=0;i<t.size();i++){
   const double phase=t[i]/p;
   int j=int((phase-int(phase))*m);
   A[j]+=w[i]; B[j]+=y[i];
  }
  for(int j=0;j<m/5;j++){A[m+j]=A[j]; B[m+j]=B[j];}
  double X[6601]={},Z[6601]={};
  for(int j=0;j<m+m/5;j++){X[j+1]=X[j]+A[j];Z[j+1]=Z[j]+B[j];}
  double best[2]={},epoch[2]={},dur[2]={};
  for(int h:{5,7,10,13,16,20,25,31,39,49}){
   if(h>m*.16)continue;
   for(int j=0;j<m;j++){
    double wi=X[j+h]-X[j],val=Z[j+h]-Z[j];
    if(wi<W*.40*h/m || wi>.4*W) continue;
    double v=(wi*Y/W-val)/std::sqrt(wi*(1-wi/W));
    int k=v<0;
    if(std::abs(v)>best[k]){
     best[k]=std::abs(v);epoch[k]=t0+(j+h*.5)/u;dur[k]=h/u;
    }
   }
  }
  std::printf("%.12g %.12g %.12g %.12g %.12g %.12g %.12g\n",p,best[0],epoch[0],dur[0],best[1],epoch[1],dur[1]);
 }
}
