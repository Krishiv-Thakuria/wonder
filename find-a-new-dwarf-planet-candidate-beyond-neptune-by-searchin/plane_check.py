"""Revisit selected southern Galactic associations outside the pilot footprint."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from galactic_case import omitted,direct,cols,Fit,folder,vec,norm,AS,exposures,filters
import galactic_case as case
import galactic_follow as follow
import galactic_null as null
from known import Catalog,intersections
from crowded_motion import tracks
from survey_match import prepare
from scipy.spatial import cKDTree


def test(label,remote):
    tile=int(label[:3])
    w=folder/label
    w.mkdir(exist_ok=True,parents=True)
    d=pd.read_csv(folder/(label+'.csv')).sort_values('mjd').reset_index(drop=True)
    s=np.load(folder/(label+'.npz'))
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=float(s['epoch']),
          limits=(53000,62500)).solve(s['state'])
    d.assign(epoch=f.epoch,**dict(zip(cols,f.state))).to_csv(w/'input.csv',index=False)
    omitted(d,f)
    cat=Catalog()
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    q=prepare(pd.read_csv(case.base/f'{tile:03d}.csv.gz'),exp,wide=True).reset_index(drop=True)
    u=vec(q.ra,q.dec)
    tree=cKDTree(u)
    for r in d.itertuples():
        j=np.flatnonzero(q.id==r.id)[0]
        print(r.id,cat.near(r.mjd,'W84',r.ra,r.dec,1),tracks(q,tree,u,j),flush=True)
    # Reuse the original control calculation in the additional field.
    t=case.fields().set_index('tile').loc[tile]
    data=null.search(tile,(t.ra,t.dec),exp)
    h=pd.DataFrame(data)
    h.to_csv(w/'null.csv',index=False)
    null.report(h)
    e=exp[AS*norm(vec(exp.ra,exp.dec)-vec(t.ra,t.dec))<9.*3600].copy()
    e['mid']=e.mjd+e.exptime/172800.
    a=e[np.min(abs(e.mid.values[:,None]-d.mjd.values),axis=1)>.55].copy()
    rd,cov,_=f.predict(a.mid.values,'W84')
    a['ra0'],a['dec0']=rd.T
    a['sep']=AS*norm(vec(a.ra,a.dec)-vec(*rd.T))/3600
    a['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    a['margin']=a.depth95+a['filter'].map(filters)-d.V.median()
    a=a[a.sep<1.12].copy().reset_index(drop=True)
    a.to_csv(w/'plane70-predictions.csv',index=False)
    print('additional exposures',len(a),'dates',a.mid.astype(int).nunique(),'precise',sum(a.sigma<1.5),flush=True)
    case.folder=w
    follow.folder=w
    if len(a):direct(a)
    h=intersections(f.state,f.epoch)
    print('anonymous',len(h),h.nsmallest(5,'sep') if len(h) else '',flush=True)
    if remote:follow.survey(d,f)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',nargs='?',default='030-3824-26855')
    p.add_argument('--remote',action='store_true')
    a=p.parse_args()
    test(a.label,a.remote)
