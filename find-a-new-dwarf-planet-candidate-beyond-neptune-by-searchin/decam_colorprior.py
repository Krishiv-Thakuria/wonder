"""Check strong within-group motions at W84 against nominal and foreground ephemerides."""
from decam_colorrate import *
from season_identify import lookup
from types import SimpleNamespace
from parallax_field import identification,ephemeris
from known import Catalog
from proximity import state
def report(i,ex,c):
    z=load(i,ex)
    if z is None:return
    d,a=z
    b=rates(d,a)
    q=b[(b.sig>=2.4)&(b.loss<2.8)&(b.smooth<6)].sort_values('sig',ascending=False).copy()
    g=Gravity(55300.,61300.)
    sky=[]
    for r in q.itertuples():
        x=a[a.objectid==r.id]
        name,sep=c.near(r.mjd,'W84',r.ra,r.dec,1)[0]
        k=np.flatnonzero(c.name==name).item()
        miss=np.nan
        if sep<150:
            f=Fit(x.mjd,'W84',x.ra,x.dec,.15,epoch=c.t[k])
            f.g=g
            v=f.evaluate(state(c,k),f.t,f.obs)[0]
            miss=max(AS*norm(v-f.v))
        sky.append(dict(id=r.id,nearest=name,screen=sep,miss=miss))
    u=q.merge(pd.DataFrame(sky),on='id') if sky else q
    return u,a
def check(fields,limit):
    folder=work/'prior'
    folder.mkdir(exist_ok=True)
    ex=all_visits()
    cat=Catalog()
    errors=0
    for i in fields:
        data=report(i,ex,cat)
        if data is None:continue
        q,obs=data
        q.to_csv(work/f'{i:03d}'/'audit.csv',index=False)
        if not len(q):continue
        pending=q[~(q.miss<1.5)]
        print(i,'strong',len(q),'unmatched',len(pending),flush=True)
        for r in pending.head(limit).itertuples():
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            x=obs[obs.objectid==r.id].sort_values('mjd')
            t=x.iloc[0]
            src=SimpleNamespace(ra=t.ra,dec=t.dec,mjd=t.mjd,id=r.id)
            try:
                live=not (folder/(r.id+'.txt')).exists()
                s=lookup(src,folder,'W84')
                lines=[k for k in s.splitlines() if k.count('|')>8 and not k.startswith('#')]
                label=identification(s)
                print(r.id,round(r.sig,2),r.ndet,label,[k[:104] for k in lines[:2]],flush=True)
                if live:time.sleep(39)
                p=folder/(r.id+'.csv')
                if label and not p.exists():
                    y=ephemeris(label,x.mjd.to_numpy(),'W84',folder)
                    err=AS*norm(vec(*y.T)-vec(x.ra,x.dec))
                    x.assign(body=label,jplra=y[:,0],jpldec=y[:,1],gap=err).to_csv(p,index=False)
                    print('worst',max(err),flush=True)
                    time.sleep(18)
                errors=0
            except (ValueError,KeyError,requests.RequestException) as e:
                print(type(e).__name__,str(e)[:95],flush=True)
                errors+=1
                if errors>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(112)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',type=int,nargs='+')
    p.add_argument('--limit',type=int,default=14)
    a=p.parse_args()
    check(a.fields,a.limit)
