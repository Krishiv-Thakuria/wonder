"""Identify known matches, held-night errors and fast moving contaminants."""
import argparse,time
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from middle_pair import dest as plane,base,ROOT,negative
from dense_validation import holdout
from known import Catalog
from survey_expected import exact
from survey_match import prepare
from survey_fields import exposures
from sky import AS,vec,norm,elements
from crowded_motion import tracks

cosmos=ROOT/'dense56'/'bridge'


def files(folder):
    return sorted(p for p in folder.glob('???-*-*.csv') if p.with_suffix('.npz').exists())


def evaluate(p,cat,q,tree,obs,loc):
    z=np.load(p.with_suffix('.npz'))
    d=pd.read_csv(p).sort_values('mjd').reset_index(drop=True)
    motion=[]
    for ident in d.id:
        i=loc[ident]
        tr=tracks(q,tree,obs,i)
        if tr:motion.append((ident,tr))
    r=d.iloc[0]
    name,sep=cat.near(r.mjd,'W84',r.ra,r.dec,1)[0]
    data=dict(key=p.stem,ids=' '.join(d.id),span=np.ptp(d.mjd),nearest=name,sep=sep,
              fast=len(motion),anchors=' '.join(j[0] for j in motion),
              support=' '.join(j[1]['support'] for j in motion))
    if sep<600:
        rd,_=exact(cat,np.flatnonzero(cat.name==name)[0],d.mjd.values)
        data['catalogMax']=max(AS*norm(vec(*rd.T)-vec(d.ra,d.dec)))
    try:data.update(holdout(d,float(z['epoch']),z['state']))
    except (ValueError,np.linalg.LinAlgError) as e:data['error']=type(e).__name__
    return data


def audit(folder,minutes):
    save=folder/'audit.csv'
    results=pd.read_csv(save).to_dict('records') if save.exists() else []
    seen={r['key'] for r in results}
    cat=Catalog()
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    end=time.monotonic()+minutes*60
    while True:
        todo=[p for p in files(folder) if p.stem not in seen]
        for tag in sorted(set(p.name[:3] for p in todo)):
            if folder==cosmos:q=pd.read_csv(ROOT/'wide'/'0056.sources.csv.bz2')
            else:q=prepare(pd.read_csv(base/(tag+'.csv.gz')),exp,wide=True)
            obs=vec(q.ra,q.dec)
            tree=cKDTree(obs)
            loc=pd.Series(np.arange(len(q)),index=q.id)
            for p in todo:
                if p.name[:3]!=tag:continue
                if (ROOT/'halt').exists():return
                try:r=evaluate(p,cat,q,tree,obs,loc)
                except (pd.errors.EmptyDataError,EOFError):continue
                seen.add(p.stem)
                results.append(r)
                print(r['key'],'r',round(r.get('r',0),1),'H',round(r.get('H',0),3),'fast',r['fast'],
                      'hold',round(r.get('hold',999.),3),'catalog',round(r.get('catalogMax',999.),3),flush=True)
                pd.DataFrame(results).to_csv(save.with_suffix('.part'),index=False)
                save.with_suffix('.part').replace(save)
        if time.monotonic()>end or (ROOT/'halt').exists() or (folder==cosmos and (folder/'056.json').exists() and not todo):break
        time.sleep(45)
    if not results:return
    summary(folder)


def summary(folder):
    w=pd.read_csv(folder/'audit.csv')
    for name in ['hold','catalogMax','H','rms','q']:
        if name not in w:w[name]=np.nan
    w['path']=w.ids.str.split().map(lambda x:' '.join(sorted(x)))
    short=w.sort_values('rms').drop_duplicates('path')
    a=short[(short.hold<1)&(short.fast==0)&~(short.catalogMax<1)]
    print('files',len(w),'distinct',len(short),'hold',sum(short.hold<1),'fast',sum(short.fast>0),
          'known',sum(short.catalogMax<1),'survived',len(a))
    print(a.sort_values('hold')[['key','r','H','q','inc','rms','hold','sep']].head(15).round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--plane',action='store_true')
    p.add_argument('--summary',action='store_true')
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    folder=plane if a.plane else cosmos
    if a.summary:summary(folder)
    else:audit(folder,a.minutes)
