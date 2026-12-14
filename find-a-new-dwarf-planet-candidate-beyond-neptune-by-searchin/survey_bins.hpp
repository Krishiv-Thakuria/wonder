// Lookup table for the first possible x coordinate of each inner visit.
// All indices point into the original ordered array. A short forward scan
// retains std::lower_bound semantics (including exact ties). Fallback for
// positions beyond the table's sky range.
struct VisitBins {
    static constexpr int count=512;
    static constexpr double width=16.;
    std::array<int,count> edge;
    VisitBins(const Obs *p,Visit v) {
        int j=v.lo;
        for(int k=0;k<count;k++){
            double x=(k-count/2)*width;
            while(j<v.hi&&p[j].h.x<x)++j;
            edge[k]=j;
        }
    }
    int start(const Obs *p,Visit v,double x)const{
        if(x<-(count/2)*width||x>=(count/2)*width){
            auto cmp=[](const Obs& a,double z){return a.h.x<z;};
            return std::lower_bound(p+v.lo,p+v.hi,x,cmp)-p;
        }
        int k=static_cast<int>(std::floor(x/width))+count/2;
        int j=edge[k];
        while(j<v.hi&&p[j].h.x<x)++j;
        return j;
    }
};
