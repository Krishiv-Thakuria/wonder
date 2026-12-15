// Fold the short, disconnected K2 campaign arrays on a single long-baseline clock.
// Input and output use native endianness with 32-bit integers and IEEE floats.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <vector>
using std::vector;
struct Campaign {
    int32_t start, len;
    vector<float> samples;
    vector<float> total;
    vector<int32_t> count;
};
int main() {
    int32_t hdr[3];
    if(fread(hdr,4,3,stdin)!=3) return 1;
    const int m=hdr[0], widths=hdr[1], n=hdr[2], cap=2200;
    if(m<2||m>10||widths<1||widths>20||n<1||n>2000000) return 2;
    vector<Campaign> a(m);
    for(auto &b:a){
        int32_t h[2];
        if(fread(h,4,2,stdin)!=2) return 3;
        b.start=h[0]; b.len=h[1];
        if(b.start<0||b.start>400000||b.len<=0||b.len>16000) return 4;
        b.samples.resize(widths*b.len);
        b.count.resize(cap); b.total.resize(cap);
        if(fread(b.samples.data(),4,b.samples.size(),stdin)!=b.samples.size()) return 5;
    }
    vector<double> grid(2*n), answers(6*n);
    if(fread(grid.data(),8,2*n,stdin)!=size_t(2*n))return 6;
    for(int k=0;k<n;k++){
        const double p=grid[2*k];
        const int d=int(grid[2*k+1]);
        if(!std::isfinite(p)||p<5||p>cap||d<0||d>=widths) return 7;
        const int bins=int(std::ceil(p));
        for(auto &b:a){
            std::fill_n(b.total.begin(),bins,0);
            std::fill_n(b.count.begin(),bins,0);
            // Round each orbit start once. A sample can contribute to the phase
            // at either edge but never appears twice at one trial phase.
            for(int cycle=std::max(0,int(b.start/p)-2);;cycle++){
                int off=int(cycle*p+0.5)-b.start;
                if(off>=b.len) break;
                int left=std::max(0,-off),right=std::min(bins,b.len-off);
                if(left>=right)continue;
                const float* data=b.samples.data()+d*b.len+(off+left);
                for(int i=left;i<right;i++){
                    float x=data[i-left]; b.total[i]+=x; b.count[i]+=(x!=0);
                }
            }
        }
        double best[2]={0,0};
        for(int i=0;i<bins;i++){
            int count=0,plus=0,minus=0;
            double total=0;
            for(auto &b:a){
                int num=b.count[i];
                double sum=b.total[i];
                total+=sum; count+=num;
                if(num>=2&&sum*sum>=1.5625*num) {
                    plus+=(sum>0);minus+=(sum<0);
                }
            }
            if(count<6||(total>0 ? plus : minus)<2) continue;
            int s=(total<0);
            if(total*total>best[s]*count){
                best[s]=total*total/count;
                answers[k*6+3*s+1]=i;
                answers[k*6+3*s+2]=count;
            }
        }
        answers[k*6]=std::sqrt(best[0]);answers[k*6+3]=std::sqrt(best[1]);
    }
    return fwrite(answers.data(),8,answers.size(),stdout)==answers.size()?0:9;
}
