"""Selected examples of DECam phase recovery. Inputs are measurements and public rows."""
from decam_phaseprior import *
import sys

packet=Path('measurements/phase-prior')
fields={51:(1533,0),59:(1518,1),271:(1009,2),296:(1517,1),
        306:(1026,0),309:(1509,4),320:(1568,0),321:(1007,4)}

def freeze():
    from decam_angulargraph import all_visits,work,points
    from decam_vrcampaign import root,ROOT
    packet.mkdir(exist_ok=True)
    ex=all_visits()
    groups=[]
    for num,(i,k) in fields.items():
        w=work/str(i)
        a=pd.read_csv(w/'groups.csv')
        ids=a[a.k==k].ids.item().split()
        x=points(w,ex)
        groups.append(x[x.objectid.isin(ids)].assign(source=f'GCT{num:04d}',field=i))
    p=root/'2'/'arc-115244_7991'
    groups.append(pd.read_csv(p/'extended.csv').assign(source='GCT0054',field=2))
    a=pd.concat(groups,ignore_index=True).sort_values(['source','mjd'])
    a.to_csv(packet/'short.csv',index=False)
    t=pd.read_csv(fetch('catalog.csv'))
    t[t.id.isin(a.source)].to_csv(packet/'elements.csv',index=False)
    q=pd.read_csv(ROOT/'dad'/'reported.csv')
    q[q.name.isin(a.source)].to_csv(packet/'w84.csv',index=False)

def replay(full=False):
    d=pd.read_csv(packet/'short.csv')
    a=pd.read_csv(packet/'elements.csv')
    a['epoch']=Time(a.last_obs.to_numpy(str)).tdb.mjd
    q=pd.read_csv(packet/'w84.csv')
    rows=[]
    for name,x in d.groupby('source'):
        x=x.sort_values('mjd')
        assert x.expnum.is_unique and x.measid.is_unique
        cat=None if full else a
        y=check(x,limit=5,cat=cat)
        h=y.iloc[0]
        assert h.id==name and h.score<1.5 and h.rms<.22 and h.motion<.35
        z=h[['x','y','z','vx','vy','vz']].to_numpy(float)
        b=q[q.name==name].copy()
        other=np.min(abs(b.mjd.to_numpy()[:,None]-x.mjd.to_numpy()),axis=1)
        b=b[other>90].copy()
        r=dict(name=name,n=len(x),days=np.ptp(x.mjd.to_numpy()),rms=h.rms,motion=h.motion,
               score=h.score,other=len(b),H=h.H)
        if len(b):
            m=Fit(b.mjd,'W84',b.ra,b.dec,.15,epoch=h.epoch)
            u=m.evaluate(z,m.t,m.obs)[0]
            gaps=AS*norm(u-m.v)
            r.update(minerr=min(gaps),mederr=np.median(gaps),maxerr=max(gaps))
            v=pd.concat([x,b.assign(sig=.15)],ignore_index=True)
            g=Fit(v.mjd,'W84',v.ra,v.dec,v.sig,epoch=h.epoch).solve(z)
            r.update(joint=g.rms,worst=max(norm(g.res)))
            if name=='GCT0054':
                assert len(b)==8 and max(gaps)<.19 and g.rms<.085
            if np.ptp(b.mjd.to_numpy())>500 and b.mjd.astype(int).nunique()>=4:
                f=Fit(b.mjd,'W84',b.ra,b.dec,.15,epoch=h.epoch,
                      limits=(x.mjd.min(),x.mjd.max())).solve(z)
                u,c,_=f.predict(x.mjd.to_numpy(),'W84')
                r.update(reverse=max(AS*norm(vec(*u.T)-vec(x.ra,x.dec))),
                         major=np.sqrt(np.linalg.eigvalsh(c)[:,1]).max())
        rows.append(r)
    y=pd.DataFrame(rows)
    print(y.round(4).to_string(index=False))
    if '--freeze' in sys.argv:y.to_csv(packet/'tests.csv',index=False)
    return y

if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay('--catalog' in sys.argv)
