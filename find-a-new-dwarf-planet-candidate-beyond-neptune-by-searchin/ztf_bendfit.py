"""Classify the accelerated triples and retain a set of admissible orbits per triple."""
from ztf_bends import *
from sky import planet,tdb,observer,AS,vec,norm,unit,C,SYSTEM,dtype,elements
from anchors import Arc
from season_fifth import negative,predict,refine
from daily_next import root as latest
from ztf_extra import cols
def records():
    return pd.read_csv(home/'groups.csv.gz',low_memory=False),pd.read_csv(home/'triples.csv.gz')
def tags(d,h):
    x=d.loc[np.unique(h[['i','j','k']].values)].copy()
    t=tdb(x.mjd.to_numpy())
    o=observer(x.mjd.to_numpy(),'I41')
    for n,name in [(9,'pluto'),(8,'neptune'),(7,'uranus'),(6,'saturn'),(5,'jupiter')]:
        v=planet(t,n)-o
        for _ in range(3):v=planet(t-norm(v)/C,n)-o
        x[name]=AS*norm(unit(v)-vec(x.ra,x.dec))
    cat=Catalog(latest)
    rows=[]
    for r in x.itertuples():
        if (ROOT/'halt').exists() or (home/'stop').exists():return
        rows.append(cat.near(r.mjd,'I41',r.ra,r.dec,1)[0])
    x['name'],x['miss']=zip(*rows)
    x.to_csv(home/'tags.csv',index=False)
    return x
def classify(h,x):
    z=x.set_index('index0')
    ids=h[['i','j','k']].values
    name=z.loc[ids.ravel(),'name'].to_numpy().reshape(ids.shape)
    ok=z.loc[ids.ravel(),'miss'].to_numpy().reshape(ids.shape)<4
    h['near']=np.where(ok.all(axis=1)&(name[:,0]==name[:,1])&(name[:,1]==name[:,2]),name[:,0],'')
    h['knownpos']=ok.sum(axis=1)
    for name,radius in [('pluto',2.),('neptune',700.),('uranus',150.),('saturn',850.),('jupiter',1000.)]:
        dist=z.loc[ids.ravel(),name].to_numpy().reshape(ids.shape)
        h[name]=(dist<radius).sum(axis=1)
        h.loc[(dist.max(axis=1)<radius)&(h.near==''),'near']=name
    print('tags',h.near.value_counts().head(12).to_dict(),flush=True)
    return h
def arc(q):
    a=np.zeros(len(q),dtype=dtype)
    a['code']=b'I41'
    for k in ('mjd','ra','dec'):a[k]=q[k]
    x=Arc(a)
    x.sig[:]=.25
    return x
def fit(h,d):
    records=[]
    for m,x in h.iterrows():
        if (ROOT/'halt').exists() or (home/'stop').exists():return
        q=d.loc[[x.i,x.j,x.k]]
        a=arc(q)
        b=a.grid(520,19)
        if b is None:continue
        st,l,rms,lo,hi=b
        e=elements(st)
        records.append(dict(trial=m,tile=x.tile,span=x.span,sag=x.sag,epoch=a.epoch,
           lo=lo,hi=hi,rms=rms,known=x.knownpos,
           **dict(zip(cols,st)),**e))
    z=pd.DataFrame(records)
    print('possible',len(z),'below .3',sum(z.rms<.3),'pure',sum((z.rms<.3)&(z.known==0)),flush=True)
    print(z.nsmallest(10,'rms')[['trial','tile','span','sag','lo','hi','rms','known','r','q','inc']].round(4).to_string(index=False))
    return z
if __name__=='__main__':
    d,h=records()
    x=tags(d,h) if not (home/'tags.csv').exists() else pd.read_csv(home/'tags.csv')
    a=classify(h,x)
    a.to_csv(home/'labeled.csv',index=False)
    u=a[(a.near=='')&(a.pluto==0)&(a.knownpos<2)]
    print('to fit',len(u),'tiles',u.tile.value_counts().head(12).to_dict(),flush=True)
    fit(u,d).to_csv(home/'fit.csv',index=False)
