"""Search public Rubin and MPC observations near new Hyper Suprime-Cam arcs."""
from daily_change import folder,DATA,dtype,np,pd,argparse
from rubin_link import screen,arc,Arc,AS,vec,norm,cols,predict,negative,observer,tdb,SYSTEM
from sky import rows,elements
from fink_archive import ROOT as fink
from rubin_groups import base,path as group
from scipy.spatial import cKDTree
from anchors import vmag


def newrows():
    d=pd.read_csv(folder/'added-slow.csv')
    a=np.fromfile(folder/'added.bin',dtype=dtype)
    ix=np.load(folder/'added-obs.npy')
    tab={}
    for u in d.itertuples():
        z=a[ix[u.start:u.start+u.n]]
        assert len(z)==u.n and len(set(z['name']))==1
        tab[u.name]=z
    return d,tab


def sources():
    z=[]
    for p in fink.glob('cone2_*/alerts.csv'):
        a=pd.read_csv(p)
        z.append(a[['ra','dec','mjd','V']].assign(id='R'+a.diaSourceId.astype(str),origin='Fink'))
    p=group(1)
    if p.exists():
        a=pd.read_csv(p).drop(columns='mjd').rename(columns={'utc':'mjd'})
        z.append(a[['ra','dec','mjd','V']].assign(id='R'+a.measurement_id.astype(str),origin='ALeRCE'))
    a=rows()
    ids=np.flatnonzero((a['code']==b'X05')&(abs(a['mjd']-61150)<100)&(abs(a['ra']-187.5)<7)&(abs(a['dec']-7)<7))
    x=a[ids]
    q=pd.DataFrame(dict(ra=x['ra'],dec=x['dec'],mjd=x['mjd'],V=x['mag']+.3,id=np.char.add('I',ids.astype(str)),origin='ITF'))
    return pd.concat(z+[q],ignore_index=True).drop_duplicates('id').sort_values('mjd').reset_index(drop=True)


def encode(q):
    a=np.zeros(len(q),dtype=dtype)
    a['code']=b'X05'
    for k in ['ra','dec','mjd']:a[k]=q[k]
    a['mag']=q.V
    return a


def candidates(d,lookup,y):
    print('pool',len(y),y.origin.value_counts().to_dict(),flush=True)
    y=y.assign(utc=y.mjd)
    out=[]
    for x in d.itertuples():
        if int(x.mjd)!=61150:continue
        obs=lookup[x.name]
        phot=vmag(obs)
        h=y[(abs(y.utc-x.mjd)>.5)&(abs(y.V-phot)<1.55)]
        if not len(h):continue
        b=screen(x,h)
        kept=0
        for j,g in b.iterrows():
            a=Arc(np.r_[obs,encode(b.loc[[j]])])
            a.sig[:len(obs)]=.105
            r=a.grid(nr=340,nv=11)
            if r is None:continue
            state,loss,rms,lo,hi=r
            if rms>.145 or loss>max(20,len(obs)*5.):continue
            kept+=1
            dist=norm(state[:3])
            out.append(dict(name=x.name,id=g.id,day=int(g.utc),mjd=g.utc,rms=rms,loss=loss,mag=phot,
                        V=g.V,H=phot-10*np.log10(dist),lo=lo,hi=hi,epoch=a.epoch,**elements(state),**dict(zip(cols,state))))
        print(x.name,'potential',len(b),'accepted',kept,flush=True)
    z=pd.DataFrame(out)
    if not len(z):return
    print('partners',len(z),'objects',z.name.nunique(),flush=True)
    print(z.groupby('name').agg(n=('id','size'),days=('day','nunique'),mag=('mag','median'),H=('H','min')).round(2).to_string(),flush=True)
    z.to_csv(folder/'rubin-pairs.csv',index=False)
    return z


if __name__=='__main__':
    d,lookup=newrows()
    y=sources()
    y.to_csv(folder/'rubin-pool.csv.gz',index=False)
    candidates(d,lookup,y)
