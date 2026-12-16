// Circular projected crossing sums at measured cadence centers.
// The planet and the secondary move toward increasing x at their conjunction.
#include <algorithm>
#include <cmath>
#include <cstdint>
struct Sample { double time, a, b, f, g, info; };
static_assert(sizeof(Sample)==6*sizeof(double));
extern "C" int collect(int n, const Sample* samples, int ns, const int* edge,
                       double pb, double da, double db, int m,
                       const double* trials, double* output) {
    constexpr double tau=6.283185307179586;
    if(n<1 || ns<1 || edge[0]!=0 || edge[ns]!=n || pb<=0) return 1;
    for(int j=0;j<m;j++){
        double p=trials[2*j], e=trials[2*j+1];
        if(!(p>4*pb) || !std::isfinite(e))return 2;
        const double radius=std::pow(p/pb,2./3.);
        // The normalized binary separation is 1. Include either stellar radius.
        double margin=p*std::asin((1+std::max(da,db))/radius)/tau;
        for(int s=0;s<ns;s++) {
            const auto first=samples+edge[s], end=samples+edge[s+1];
            if(end<=first || end>samples+n) return 3;
            auto res=output+(j*ns+s)*8;
            const int k0=static_cast<int>(std::ceil((first->time-e-margin)/p));
            const int k1=static_cast<int>(std::floor(((end-1)->time-e+margin)/p));
            for(int k=k0;k<=k1;k++) {
                double center=e+k*p;
                auto it=std::lower_bound(first,end,center-margin,
                  [](const Sample& a,double u){return a.time<u;});
                for(;it!=end && it->time<center+margin;++it) {
                    const double x=radius*std::sin(tau*(it->time-center)/p);
                    for(int b=0;b<2;b++) {
                        if(std::abs(x-(b?it->b:it->a))>=(b?db:da)) continue;
                        auto z=res+4*b;
                        z[0]+=it->f; z[1]+=it->g; z[2]+=it->info; z[3]+=1;
                    }
                }
            }
        }
    }
    return 0;
}
