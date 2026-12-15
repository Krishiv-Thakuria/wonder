"""Check all four visits of an apparent bright retrograde fit."""
from rubin_tap import *
from rubin_patch import region_data
from stripe_deep import analyze
from season_identify import lookup
from known import Catalog
from sky import elements,vec,norm,AS,basis
from orbit import Fit
from ztf_extra import cols
from pathlib import Path

w=base/'cross-18-30-90'
folder=w/'test80'
saved=Path('measurements')


def freeze():
    for path,dest in [(w/'verified.csv','model'),(w/'support.csv','obs'),(folder/'stack.csv','stack')]:
        (saved/f'retro80-{dest}.csv').write_bytes(path.read_bytes())
    q=pd.read_csv(folder/'other.csv')
    q.sort_values('sep').drop_duplicates(subset='visit').to_csv(saved/'retro80-others.csv',index=False)


def review(g,m):
    p=pd.read_csv(saved/'retro80-stack.csv')
    print('DR10 central scores',p.pivot(index='id',columns='band',values='sn').round(2))
    q=pd.read_csv(saved/'retro80-others.csv')
    y=g.predict(q.utc.values,'X05')[0]
    d=AS*norm(vec(q.ra,q.dec)-vec(*y.T))
    np.testing.assert_allclose(d,q.sep,rtol=.0001,atol=.001)
    other=q[abs(q.utc-m.mjd.max())>.5]
    print('nearest alerts in other visits',other[['utc','sep','sigma']].round(3).to_string(index=False))


def data(live):
    if live:
        b=pd.read_csv(w/'verified.csv',dtype={'name':str})
        m=pd.read_csv(w/'support.csv',dtype={'name':str,'code':str})
        folder.mkdir(exist_ok=True)
    else:
        b=pd.read_csv(saved/'retro80-model.csv',dtype={'name':str})
        m=pd.read_csv(saved/'retro80-obs.csv',dtype={'name':str,'code':str})
    return b.iloc[0],m.sort_values('mjd').reset_index(drop=True)


def model(b,m):
    def fit(u):
        return Fit(u.mjd.values,u.code.values.astype('S3'),u.ra.values,u.dec.values,
                   np.where(u.code=='X05',.18,.30),epoch=b.epoch,limits=(51000.,62500.)).solve(b[cols].values.astype(float))
    g=fit(m)
    g.report()
    cat=Catalog()
    for day,q in m.groupby(m.mjd.astype(int)):
        r=q.iloc[0]
        t=q.mjd.values
        p=g.predict(t,r.code)[0]
        scale=24*np.ptp(t)
        h=basis(vec(r.ra,r.dec))[:2]
        dt=24*(t-t.mean())
        def rate(u):
            return (dt@(u-u.mean(axis=0)))@h.T*AS/(dt@dt)
        v=rate(vec(q.ra,q.dec))
        a=rate(vec(*p.T))
        try:
            f=fit(m.drop(q.index))
            u=f.predict(t,r.code)[0]
            loss=max(AS*norm(vec(*u.T)-vec(q.ra,q.dec)))
        except (ValueError,np.linalg.LinAlgError):loss=np.nan
        print(day,r['name'],'rate',v.round(3),'predicted',a.round(3),'hold',round(loss,4),
              'near',cat.near(r.mjd,r.code,r.ra,r.dec,1),flush=True)
    return g


def rubin(g,m):
    r=m.iloc[-1]
    d=region_data(r,.42)
    pred,c,_=g.predict(d.utc.values,'X05')
    d['sep']=AS*norm(vec(*pred.T)-vec(d.ra,d.dec))
    d['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    d.to_csv(folder/'other.csv',index=False)
    print('local Rubin',len(d),'dates',d.utc.astype(int).nunique(),flush=True)
    print(d.sort_values('sep').groupby(d.utc.astype(int)).head(1)[['utc','sep','sigma','mag','band']].round(4).to_string(index=False),flush=True)


def live(m):
    tbl=[]
    for u in m.groupby(m.mjd.astype(int)).head(1).itertuples():
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        print(u.id,u.name,u.mjd,flush=True)
        try:
            t=lookup(u,folder,u.code)
            print([z[:148] for z in t.splitlines() if '|' in z and not z.startswith('#')][:3],flush=True)
            q=analyze(u)
            print(q.round(4).to_string(index=False),flush=True)
            tbl.append(q)
            pd.concat(tbl,ignore_index=True).to_csv(folder/'stack.csv',index=False)
        except Exception as e:
            print('error',type(e).__name__,str(e)[:95],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(22)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--rubin',action='store_true')
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    b,d=data(a.live or a.rubin)
    g=model(b,d)
    if a.rubin:rubin(g,d)
    if a.live:live(d)
    if not a.live and not a.rubin:review(g,d)
