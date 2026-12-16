// Map each Keplerian planet crossing back to its barycentric longitude of conjunction.
// The phase shift ADDS projected longitude. For pos() in cmclean.py, use -1 for
// forward, +1 for reverse and 0 for stationary. See CMORIENTATION.md.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
template<class V> bool receive(V& v){return std::fread(v.data(),sizeof(v[0]),v.size(),stdin)==v.size();}
inline double arcs(double z){const double y=z*z;return z*(1+y*(1./6+y*(.075+y*(5./112+y*(35./1152)))));}
int main(){
    std::vector<int32_t> dims(3);
    if(!receive(dims)) return 1;
    const int n=dims[0],m=dims[1],way=dims[2];
    if(n<1000||n>800000||m<1||m>500000||std::abs(way)>1)return 2;
    std::vector<double> cfg(5),t(n),sa(n),sb(n),periods(m),out(m*7);
    std::vector<float> signal(n),weight(n);
    if(!receive(cfg)||!receive(t)||!receive(sa)||!receive(sb)||!receive(signal)||!receive(weight)||!receive(periods))return 3;
    const double pb=cfg[0],ar=cfg[1],r=cfg[2],minweight=cfg[3],pi=3.141592653589793;
    std::vector<double> sums(10000),weights(10000);
    for(int j=0;j<m;j++){
        const double p=periods[j], alpha=std::pow(pb/p,2./3.);
        const int nb=int(std::round(5*pi*ar/(alpha*r)));
        if(nb<15||nb>=9900||p<2.2||p>140)return 4;
        std::fill_n(sums.begin(),nb+5,0.);
        std::fill_n(weights.begin(),nb+5,0.);
        const double shift=way*nb/(2*pi), rate=nb/p;
        for(int i=0;i<n;i++){
            const double b=t[i]*rate;
            int a=int(std::floor(b+shift*arcs(alpha*sa[i])+.5))%nb;
            if(a<0)a+=nb;
            sums[a]+=signal[i];weights[a]+=weight[i];
            if(way){
                int c=int(std::floor(b+shift*arcs(alpha*sb[i])+.5))%nb;
                if(c<0)c+=nb;
                sums[c]+=signal[i];weights[c]+=weight[i];
            }
        }
        for(int i=0;i<4;i++){sums[nb+i]=sums[i];weights[nb+i]=weights[i];}
        double s=0.,w=0.,best[2]={0.,0.};
        for(int i=0;i<4;i++){s+=sums[i];w+=weights[i];}
        for(int i=0;i<nb;i++){
            s+=sums[i+4];w+=weights[i+4];
            int h=s<0;
            if(w>minweight&&s*s>best[h]*w){
                best[h]=s*s/w;
                out[j*7+3*h]=std::sqrt(best[h]);out[j*7+3*h+1]=(i+2)%nb;out[j*7+3*h+2]=w;
            }
            s-=sums[i];w-=weights[i];
        }
        out[j*7+6]=nb;
    }
    return std::fwrite(out.data(),sizeof(double),out.size(),stdout)==out.size()?0:5;
}
