"""Follow the three-night pair search with lower flux limits, including assigned sources."""
from xmm_epochs import *
def first():
    w=wide/'000-1'
    d=pd.read_csv(w/'visits.csv.gz')
    r=pd.read_csv(w/'fits.csv')
    return d[d.case==1].sort_values('utc').reset_index(drop=True),r[r.case==1].iloc[0]

def extend():
    d,r=first()
    f=force(d,r)
    a=query(f,61340.,61390.,floor=340)
    z=a[(a.dist<4.5*a.sigma+2.)&(abs(a.V-d.V.median())<1.33)].sort_values('utc').reset_index(drop=True)
    z['seed']=z.measurement_id.isin(d.measurement_id)
    print(z[['utc','V','dist','sigma','ssobjectid','reliability','seed']].round(5).to_string(index=False))
    for trial in (z[z.utc<61360.],z):
        g=summarize(trial,r,len(trial))
        y=at(g,z)
        print(np.c_[y.utc,y.dist,y.sigma].round(4))
    return d,r,z
if __name__=='__main__':extend()
