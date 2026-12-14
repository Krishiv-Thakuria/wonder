// Keep the best supporting quartet per detection and union shared members.
// This reduces storage from the number of passing combinations to O(rows).
struct Vote {
    int i=0,j=0,k=0,l=0;
    double g=0,w=0,rms=0,speed=0,rank=1e50;
};
struct Votes {
    vector<int> parent;
    vector<count_t> support;
    vector<Vote> best;
    explicit Votes(int n):parent(n),support(n),best(n) {
        for(int i=0;i<n;i++)parent[i]=i;
    }
    int root(int x) {
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    }
    void add(int i,int j,int k,int l,double g,double w,double rms,double speed,double dt) {
        double rank=rms+2./dt;
        for (int m:{i,j,k,l}) {
            int a=root(m), b=root(i);
            if(a<b)parent[b]=a;
            else parent[a]=b;
            ++support[m];
            if(rank<best[m].rank)best[m]=Vote{i,j,k,l,g,w,rms,speed,rank};
        }
    }
    void write(FILE* out) {
        for(int m=0;m<(int)parent.size();m++)if(support[m]){
            auto v=best[m];
            fprintf(out,"%d,%d,%lld,%d,%d,%d,%d,%.14g,%.14g,%.7g,%.7g\n",
                    m,root(m),support[m],v.i,v.j,v.k,v.l,v.g,v.w,v.rms,v.speed);
        }
    }
};
