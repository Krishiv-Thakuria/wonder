"""Predict other nights and test the only passing high-latitude deep field path."""
from north_search import *
from ztf_extra import cols
from sky import elements
from orbit import Fit
from stripe_deep import analyze
from galactic_follow import identify
from pathlib import Path

w=base/'dense'/'000'
saved=Path('measurements')


def load(live):
    p=w/'support.csv' if live else saved/'highlat-anchors.csv'
    q=w/'trials.csv' if live else saved/'highlat-fit.csv'
    a=pd.read_csv(p).sort_values('mjd')
    z=pd.read_csv(q)
    passing=z[z.hold<1]
    assert len(passing)==1
    r=passing.iloc[0]
    assert set(a.id)==set(r.ids.split())
    g=Fit(a.mjd.values,'W84',a.ra.values,a.dec.values,.2,epoch=r.epoch,limits=(55800.,59350.)).solve(r[cols].to_numpy(dtype=float))
    print('fit',elements(g.state),'rms',g.rms,'hold',r.hold,flush=True)
    return a,g


def deeper(a):
    images=[]
    for r in a.itertuples():
        if (ROOT/'halt').exists():return
        try:
            d=analyze(r)
            if len(d):
                print('stack',r.id,d.sn.round(2).to_list(),d.sep.round(2).to_list(),flush=True)
                images.append(d)
                pd.concat(images,ignore_index=True).to_csv(w/'dr10.csv',index=False)
        except Exception as e:
            print(type(e).__name__,str(e)[:120],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(12)


def other(a,g):
    raw=pd.read_csv(base/'000.csv.gz')
    q=sample(raw,all_visits())
    x=q[~q.id.isin(a.id)].copy()
    x=x[np.min(abs(x.mjd.values[:,None]-a.mjd.values),axis=1)>.5].copy()
    t,i=np.unique(x.mjd,return_inverse=True)
    p,c,_=g.predict(t,'W84')
    x['distance']=AS*norm(vec(x.ra,x.dec)-vec(*p.T)[i])
    x['uncertainty']=np.sqrt(np.linalg.eigvalsh(c)[:,1])[i]
    x['model_ra'],x['model_dec']=p[i].T
    inside=AS*norm(vec(*p.T)-vec(7.,-43.))<.225*3600
    print('others',len(x),'exposure times',len(t),'predictions in cone',sum(inside),'nights',len(np.unique(t[inside].astype(int))),flush=True)
    print('nearest',x.nsmallest(4,'distance')[['mjd','filter','distance','uncertainty','V']].round(4).to_string(index=False),flush=True)
    df=pd.DataFrame(dict(mjd=t,ra=p[:,0],dec=p[:,1],sigma=np.sqrt(np.linalg.eigvalsh(c)[:,1]),inside=inside,
       closest=x.groupby('mjd').distance.min().to_numpy(),tested=x.groupby('mjd').size().to_numpy()))
    df.to_csv(w/'other-times.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    args=p.parse_args()
    a,g=load(args.live)
    if args.live:
        other(a,g)
        deeper(a)
        identify(a)
