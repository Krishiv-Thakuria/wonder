"""Look for fast movers and test independent positions on multi-year paths."""
import argparse,time
from pathlib import Path
import numpy as np,pandas as pd
from south_edge import dest,ROOT,cols,exposures,prepare
from crowded_motion import tracks
from scipy.spatial import cKDTree
from sky import AS,norm,vec,elements
from season_identify import lookup,hits
from known import Catalog,intersections
from orbit import Fit


def passing(i,w=None):
    if w is None:w=dest/f'{i:03d}'
    if not (w/'trials.csv').exists():return
    a=pd.read_csv(w/'trials.csv')
    if 'hold' not in a:return
    p=pd.read_csv(w/'positions.csv').set_index('id')
    for j,s in a[a.hold<1.].iterrows():
        yield j,s,p.loc[s.ids.split()].sort_values('mjd').reset_index()


def test(i,remote=False,w=None):
    trials=list(passing(i,w))
    if not trials:return
    if w is None:w=dest/f'{i:03d}'
    raw=pd.read_csv(ROOT/'fields'/f'{i:04d}.csv.gz')
    q=prepare(raw,exposures().sort_values('mjd').reset_index(drop=True),wide=True).reset_index(drop=True)
    xyz=vec(q.ra,q.dec)
    tree=cKDTree(xyz)
    cat=Catalog()
    site=ROOT/'skybot'
    site.mkdir(exist_ok=True)
    known=set(pd.read_csv('measurements/gonggong.csv').id)
    for j,s,d in trials:
        if set(d.id)<=known:continue
        print(i,j,'au',round(s.r,3),'H',round(s.H,3),'inclination',round(s.inc,2),'hold',s.hold,flush=True)
        h=w/f'fit{j}'
        h.mkdir(exist_ok=True)
        fast=[]
        for m in d.itertuples():
            k=int(np.flatnonzero(q.id==m.id)[0])
            f=tracks(q,tree,xyz,k)
            print(m.id,cat.near(m.mjd,'W84',m.ra,m.dec,1),f,flush=True)
            if f:fast.append(dict(id=m.id,**f))
        if fast:
            z=pd.DataFrame(fast)
            z.to_csv(h/'fast.csv',index=False)
            ids=set(' '.join(z.support).split())
            q[q.id.isin(ids)].to_csv(h/'support.csv',index=False)
        use=q[~q.id.isin(d.id)].copy()
        t,ix=np.unique(use.mjd.values,return_inverse=True)
        fit=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=s.epoch,
                limits=(min(t)-1,max(t)+1)).solve(s[cols].values.astype(float))
        rd,c,_=fit.predict(t,'W84')
        err=AS*norm(vec(*rd.T)[ix]-vec(use.ra,use.dec))
        use['sep']=err
        use['sigma']=np.sqrt(np.maximum(0,np.linalg.eigvalsh(c)[:,1]))[ix]
        use=use.sort_values('sep')
        print('nearest independent',use[['mjd','id','V','sep','sigma']].head(4).round(4).to_string(index=False),flush=True)
        use.head(30).to_csv(h/'nearest.csv',index=False)
        knownobs=intersections(fit.state,fit.epoch).sort_values('sep')
        knownobs.to_csv(h/'itf.csv',index=False)
        print('itf',knownobs.head(7).round(4).to_string(index=False),flush=True)
        if remote and not fast:
            d['ra']%=360.
            for m in d.sort_values('err').itertuples():
                if (site/(m.id+'.txt')).exists():continue
                try:
                    print(m.id,lookup(m,site)[:75],flush=True)
                except Exception as ex:
                    print('lookup',str(ex)[:115],flush=True)
                    break
                if len(hits(d,site))>=2:break
                time.sleep(9)
        matches=hits(d,site)
        print('matches',matches,flush=True)
        if matches:pd.DataFrame(matches).to_csv(h/'matches.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('--remote',action='store_true')
    a=p.parse_args()
    test(a.tile,a.remote)
