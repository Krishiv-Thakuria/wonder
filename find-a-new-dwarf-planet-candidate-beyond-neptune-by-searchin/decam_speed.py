"""Profile angular velocity and brightness on the complete short NSC trails."""
from decam_trails import *
from sky import dtype,elements,dot,tdb
from anchors import Arc
from ztf_extra import cols
from season_fifth import predict
def arc(d):
    a=np.zeros(len(d),dtype=dtype)
    a['code']=b'W84'
    for k in ['ra','dec','mjd']:a[k]=d[k]
    return Arc(a)
def compare(v,s):
    c=arc(v)
    # Compare a continuous velocity measurement with circular and escape bounds.
    # Include the actual observatory motion over these exact exposures.
    t=24*(v.mjd.to_numpy()-s.mjd)
    h=AS*c.xy
    u=t@h/(t@t)
    ref=-AS*(t@c.local[:,:2])/(t@t)
    r=np.geomspace(28.,700.,620)
    est=np.linalg.norm(u[None,:]-ref/r[:,None],axis=1)
    maxvel=(2*SYSTEM/r)**.5/r*AS/24
    loss=(est-maxvel)*s.lever/max(.13,s.rms)
    margin=loss.min()
    best=r[est.argmin()]
    z=(loss<2.75)
    return dict(refx=ref[0],refy=ref[1],projected=norm(ref),margin=margin,rmin=min(r[z],default=0),
         rmax=max(r[z],default=0),best=best,H0=s.V-10*np.log10(best),loH=s.V-10*np.log10(max(r[z],default=1.)))
def load():
    return pd.read_csv(folder/'selected.csv'),pd.read_csv(folder/'data.csv').set_index('id',drop=False)
def review():
    m,d=load()
    cat=Catalog(latest)
    rows=[]
    for s in m.itertuples():
        if (ROOT/'halt').exists() or (folder/'halt').exists():return
        v=d.loc[s.ids.split()].sort_values('mjd')
        rec=compare(v,s)
        if rec['margin']<2.75:
            name,gap=cat.near(s.mjd,'W84',s.ra,s.dec,1)[0]
            rec.update(near=name,prior=gap)
            c=arc(v)
            prof=c.grid(225,11)
            if prof is not None:
                st,loss,rms,lo,hi=prof
                e=elements(st)
                rec.update(r=e['r'],gmin=lo,gmax=hi,epoch=c.epoch,**dict(zip(cols,st)))
        rows.append(rec)
    x=pd.concat([m,pd.DataFrame(rows).rename(columns={'vx':'dx','vy':'dy'})],axis=1)
    x.to_csv(folder/'motion.csv',index=False)
    q=x[x.margin<2.75]
    u=q[(q.loH<6.1)&(q.prior>20)]
    print('sets',len(x),'possible',len(q),'near',sum(q.prior<20),'bright allowed',len(u),'bright nominal',sum(u.H0<6.1),flush=True)
    print(q[q.prior<20][['id','n','near','prior','S','best','H0']].head(8).round(3).to_string(index=False))
    print(u.nlargest(15,'S')[['id','field','n','mjd','V','S','speed','projected','best','H0','rmin','rmax','prior']].round(3).to_string(index=False))
if __name__=='__main__':review()
