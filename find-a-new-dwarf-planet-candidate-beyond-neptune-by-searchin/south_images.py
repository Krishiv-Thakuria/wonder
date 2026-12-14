"""Use independent DECam nights to challenge sparse southern associations."""
import argparse,time
from pathlib import Path
import numpy as np,pandas as pd
from south_audit import passing,dest,exposures,cols,Fit,norm,AS,vec
from legacy import request,frames,score
from season_flux import recover


def predict(i,k):
    _,s,d=next(x for x in passing(i) if x[0]==k)
    f=Fit(d.mjd.to_numpy(),'W84',d.ra.to_numpy(),d.dec.to_numpy(),.20,epoch=s.epoch,limits=(54500.,61900.))
    f.solve(s[cols].to_numpy(dtype=float))
    a=exposures().sort_values('mjd')
    a=a[norm(vec(a.ra,a.dec)-vec(d.ra.iloc[0],d.dec.iloc[0]))*AS<5*3600].copy()
    a['mid']=a.mjd+a.exptime/172800.
    a=a[abs(a.mid.values[:,None]-d.mjd.values).min(axis=1)>3.].copy()
    pos,cov,_=f.predict(a.mid.to_numpy(),'W84')
    a['cam']=norm(vec(*pos.T)-vec(a.ra,a.dec))*AS/3600
    a['ra'],a['dec']=pos.T
    a['expected']=d.V.median()-a['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.1})
    a['margin']=a.depth95-a.expected
    a['sigma']=np.sqrt(np.maximum(0,np.linalg.eigvalsh(cov)[:,1]))
    b=a[(a.cam<.88)&(a.sigma<.45)&(a.margin>1.2)&(a.fwhm<1.45)&(a['filter'].isin(['i','g','r','z']))]
    b=b.sort_values(['margin','cam'],ascending=[False,True]).drop_duplicates('expnum')
    b=b.assign(rank=b.groupby(b.mid.astype(int)).cumcount()).sort_values(['rank','margin'],ascending=[True,False])
    return b,f,d


def run(i,k,n,maxtries=7,replay=False):
    tag=f'edge-{i}-{k}'
    w=dest/f'{i:03d}'/f'fit{k}'
    (w/'support').mkdir(exist_ok=True,parents=True)
    if replay:
        d=pd.read_csv('measurements/'+tag+'-input.csv')
        z=d.iloc[0]
        f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=z.epoch,limits=(54500,61900))
        f.solve(z[cols].to_numpy(dtype=float))
        b=pd.read_csv('measurements/'+tag+'-test.csv')
        maxtries=n=len(b)
    else:
        b,f,d=predict(i,k)
        d.assign(epoch=f.epoch,**dict(zip(cols,f.state))).to_csv(w/(tag+'-input.csv'),index=False)
    print('available',len(b),flush=True)
    b.to_csv(w/'support'/(tag+'-pred.csv'),index=False)
    got=[]
    for r in b.head(maxtries).itertuples():
        if (dest/'stop').exists() or (dest.parent/'halt').exists():break
        try:
            p=request('season-'+tag+'-'+str(r.expnum),r.ra,r.dec,size=144)
            a=next(frame for frame in frames(p) if frame[0]['expnum']==r.expnum)
            v=score(a,[r.ra,r.dec])
            if v is None:continue
            got.append(dict(target=True,expected=r.expected,pred_exp=r.expnum,sigma=r.sigma,**v))
            print(r.expnum,r.mid,r.expected,r.sigma,v['sn'],flush=True)
            if len(got)>=n:break
        except Exception as err:
            print('missing',r.expnum,type(err).__name__,flush=True)
            time.sleep(4)
    if got:
        g=pd.DataFrame(got)
        g.to_csv(w/(tag+'-legacy.csv'),index=False)
        b[b.expnum.isin(g.pred_exp)].to_csv(w/(tag+'-test.csv'),index=False)
        recover(tag,folder=w,fitted=(f,d))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('trial',type=int)
    p.add_argument('--n',type=int,default=2)
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    run(a.tile,a.trial,a.n,replay=a.replay)
