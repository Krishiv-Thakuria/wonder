"""Refit mixed 2+2 date orbits, then predict independent visits with gravity."""
from sky_joint import *
from ztf_extra import offsets
from ztf_pluto import separation

def vectors(s):
    t=tdb(s.mjd.to_numpy())
    o=observer(s.mjd.to_numpy(),s.code.to_numpy())
    return t,o,vec(s.ra,s.dec)

def predict(f,t,o):
    at=f.g.integrate(f.state,f.epoch,t.min()-6,t.max()+1,False)
    te=t
    for _ in range(4):
        q=at(te)[:,:3]-o
        te=t-norm(q)/173.1446326846693
    return unit(q)
def solve(v,a,c,cache):
    f=Fit(v.mjd,v.code.to_numpy(),v.ra,v.dec,np.where(v.code==site,.23,.26),epoch=float(a.epoch))
    f.solve(a[statecols].to_numpy(float))
    e=elements(f.state)
    d=dict(**e,chi=f.chi2,rms=f.rms,worst=max(norm(f.res)),epoch=f.epoch,
           H=np.median(v.V[v.code==site])-5*np.log10(e['r']*norm(f.state[:3]-f.obs).mean()),
           **dict(zip(statecols,f.state)))
    candidates=[]
    for code,y in v.groupby('code'):
        r=y.iloc[0]
        if r.id not in cache:cache[r.id]=c.near(r.mjd,code,r.ra,r.dec,1)[0]
        body,near=cache[r.id]
        worst=np.nan
        if near<480:
            j=np.flatnonzero(c.name==body).item()
            g=Fit(y.mjd,code,y.ra,y.dec,.24,epoch=c.t[j])
            u=g.evaluate(state(c,j),g.t,g.obs)[0]
            worst=max(norm(u-vec(y.ra,y.dec))*AS)
        d[code+'body']=body
        d[code+'near']=near
        d[code+'worst']=worst
    return f,d
def held(f,v,d,t,o,u):
    b=d.mjd.to_numpy()
    keep=np.min(abs(b[:,None]-v.mjd.to_numpy()),axis=1)>.5
    if not keep.any():return [],[]
    pred=predict(f,t[keep],o[keep])
    gap=norm(pred-u[keep])*AS
    stats=[int(len(pred)),float(min(gap))]
    take=gap<20.
    if not take.any():return stats,[]
    z=AS*np.einsum('nij,nj->ni',basis(pred[take])[:,:2],u[keep][take]-pred[take])
    err=norm(z[:,None]-offsets)
    k=err.argmin(axis=1)
    a=d[keep].iloc[np.flatnonzero(take)].copy()
    a['sep']=err.min(axis=1)
    a['control']=k
    return stats,a[a.sep<2.5].to_dict('records')
def one(w,r,c,cache):
    a=pd.read_csv(w/'states.csv.gz')
    d=table(r)
    s=pd.read_csv(w/'seeds.csv.gz').set_index('idx')
    assert (d.loc[s.index].id==s.id).all()
    t,o,u=vectors(d)
    out=[];hits=[]
    for j,row in a.iterrows():
        if stop() or (base/'stop').exists():break
        if j and j%120==0:
            print('refit',r.tile,j,'hits',len(hits),flush=True)
            pd.DataFrame(out).to_csv(w/'partial.csv',index=False)
            if len(hits):pd.DataFrame(hits).to_csv(w/'partial-hits.csv',index=False)
        v=s.loc[row[keys].to_numpy(int)]
        if min(separation(v[v.code=='I41']))<1.7:continue
        try:
            f,q=solve(v,row,c,cache)
            if q['e']<1 and q['rms']<.36:
                f.g=type(f.g)(min(f.epoch,t.min())-15,max(f.epoch,t.max())+15)
                z,h=held(f,v,d,t,o,u)
                if z:q['trials'],q['nearest']=z
                hits.extend(dict(tile=r.tile,row=j,**item) for item in h)
            q.update(row=j,tile=r.tile,ids=' '.join(v.id))
            out.append(q)
        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as exc:
            print('issue',r.tile,j,str(exc)[:75],flush=True)
    q=pd.DataFrame(out)
    if len(hits):pd.DataFrame(hits).to_csv(w/'hits.csv',index=False)
    if len(q):
        q.to_csv(w/'gravity.csv',index=False)
        print('tile',r.tile,'fits',len(q),'bound',sum(q.e<1),'known',sum((q.Q55worst<1.6)|(q.I41worst<1.6)),'hits',len(hits),flush=True)
    return q,hits
def run(folder=base):
    c=Catalog()
    cache={}
    for r in fields().itertuples():
        if stop() or (base/'stop').exists():break
        w=folder/str(r.tile)
        if (w/'states.csv.gz').exists() and not (w/'gravity.csv').exists():one(w,r,c,cache)
if __name__=='__main__':run()
