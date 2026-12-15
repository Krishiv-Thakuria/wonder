// Compare a timing bank to two missions. One offset per observing block, shared across all orbits.
// The observed row is checked independently in Python using absolute cycle numbers.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include <array>
using namespace std;
struct Orbit {double p,e;};
struct Profile {float z[4][2];};
struct Block {int start;vector<Profile> table;};
struct Sum {double y[2]={};int count=0, available=0;};
struct Score {double best=-1.e6,id=-1,width=-1;};
int main(){
    int n,m,b,kepler;
    if(scanf("%d %d %d %d|",&n,&m,&b,&kepler)!=4 || n<1||n>10000||m<1||m>100000||b>60||kepler<1||kepler>=b)return 1;
    vector<Orbit> bank(n);
    if(fread(bank.data(),sizeof(Orbit),n,stdin)!=size_t(n))return 2;
    for(auto v:bank)if(v.p<100||!isfinite(v.p)||!isfinite(v.e))return 3;
    vector<double> shift(b*m);
    if(fread(shift.data(),sizeof(double),b*m,stdin)!=size_t(b*m))return 4;
    vector<Block> fields(b);
    for(auto& block:fields){
        int header[2];
        if(fread(header,sizeof(int),2,stdin)!=2||header[1]<10||header[1]>50000)return 5;
        block.start=header[0];
        block.table.resize(header[1]);
        if(fread(block.table.data(),sizeof(Profile),header[1],stdin)!=size_t(header[1]))return 6;
    }
    for(int d=0;d<m;d++){
        Score best[2];
        for(int i=0;i<n;i++){
            const auto orbit=bank[i];
            Sum totals[2][4];
            for(int j=0;j<b;++j){
                const auto& block=fields[j];
                auto& results=totals[j>=kepler];
                const double delta=shift[d*b+j];
                const double k=ceil((block.start-.5-orbit.e)/orbit.p-delta);
                const double base=orbit.e+(k+delta)*orbit.p-block.start;
                bool used[4]={};
                for(int cycle=0;;cycle++){
                    int l=int(floor(.5+base+orbit.p*cycle));
                    if(l>=int(block.table.size()))break;
                    if(l<0)continue;
                    const auto& values=block.table[l];
                    for(int w=0;w<4;++w){
                        auto& a=results[w];
                        if(values.z[w][0]==0&&values.z[w][1]==0)continue;
                        a.y[0]+=values.z[w][0];a.y[1]+=values.z[w][1];++a.count;used[w]=true;
                    }
                }
                for(int w=0;w<4;++w)results[w].available+=used[w];
            }
            for(int w=0;w<4;w++){
                const auto &a=totals[0][w], &c=totals[1][w];
                if(a.count<3||c.count<3||a.available<2||c.available<2)continue;
                const double u=1./sqrt(a.count), v=1./sqrt(c.count);
                const double val[2]={min(min(a.y[0],a.y[1])*u,min(c.y[0],c.y[1])*v),-max(max(a.y[0],a.y[1])*u,max(c.y[0],c.y[1])*v)};
                for(int sign=0;sign<2;sign++)if(val[sign]>best[sign].best)
                    best[sign]={val[sign],double(i),double(w)};
            }
        }
        if(fwrite(best,sizeof(Score),2,stdout)!=2)return 7;
    }
}
