"""Audit the moving triple found without target coordinates in east14."""
import argparse
import numpy as np,pandas as pd
from sky import DATA,AS,norm,vec,basis
from blind_tracks import load,trackrows,obs_for,Arc,fields,ROOT,predict,coords,unproject
from known import Catalog
from duplicate import archive
from proximity import compare

def selected():
    key='east14'
    a=load(key,True)
    tr=pd.read_csv(ROOT/key/'trails.csv')
    # The single-night search is complete before the two checks or the MPC
    # catalog are examined. Select its highest minimum signal-to-noise triple.
    r=tr.loc[tr.sn.idxmax()]
    train=trackrows(r,a)
    arc=Arc(obs_for(train))
    state,c,rms,lo,hi=arc.grid()
    print('single-night profile',rms,lo,hi,flush=True)
    t=np.array([b.mjd.iloc[0] for b in a])
    p=predict(state,arc.epoch,t,fields[key][:2])
    rd=unproject(p,fields[key][:2])
    print('back-predicted positions for earlier triplet',rd[:3])
    print('offsets east,north arcsec',p[:3])
    tests=[]
    for i in [6,7]:
        sep=norm(coords(a[i])-p[i])
        v=a[i].iloc[sep.argmin()]
        print(int(v.exp),'error',sep.min(),'sn',v.sn,'G proxy',v.mag)
        tests.append(v)
    return train+tests,p,rd

def audit(traces):
    a=obs_for(traces)
    cat=Catalog()
    c=a[0]
    near=cat.near(c['mjd'],'T14',c['ra'],c['dec'],3)
    print('closest three',near,flush=True)
    name=near[0][0]
    if '(444745)' not in name:raise ValueError('catalog changed, review identity')
    j=np.flatnonzero(cat.name==name)[0]
    ds=compare(cat,a,j)
    print('perturbed propagation, arcsec',np.round(ds,4))
    official=archive(name)
    official=official[np.isin(official['code'],[b'568',b'T14'])]
    out=[]
    for v,res in zip(traces,ds):
        d=abs(official['mjd']-v.mjd)*86400
        y=official[d.argmin()]
        if d.min()>2:raise ValueError('no contemporaneous published position')
        u=vec(y['ra'],y['dec'])
        off=basis(u)[:2]@(vec(v.ra,v.dec)-u)*AS
        out.append(dict(exp=int(v.exp),mjd=v.mjd,ra=v.ra,dec=v.dec,mag=v.mag,sn=v.sn,
                        code=y['code'].decode(),seconds=d.min(),east=off[0],north=off[1],sep=norm(off),
                        catalog=res))
    tab=pd.DataFrame(out)
    tab.to_csv(ROOT/'east14'/'known.csv',index=False)
    print(tab.round(7).to_string(index=False))
    print('vs MPC RMS arcsec',np.mean(tab.sep**2)**.5)

def outside(pred,rd):
    from field_download import fetch
    from blind_catalog import extract,output_dir
    from pixels import project
    key='check14'
    ra,dec=rd[:3].mean(axis=0)
    ids=fields['east14'][3][:3]
    fields[key]=(float(ra),float(dec),.065,ids)
    traces=[]
    for i,e in enumerate(ids):
        fetch(key,e)
        extract(key,e)
        d=pd.read_csv(output_dir(key,e)/'peaks.csv')
        pos=project(d[['ra','dec']].values,fields['east14'][:2])
        sep=norm(pos-pred[i])
        v=d.iloc[sep.argmin()]
        print(e,'six-day error',sep.min(),'sn',v.sn,'G proxy',v.mag,flush=True)
        traces.append(v)
    return traces

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--outside',action='store_true')
    args=p.parse_args()
    rows,pred,rd=selected()
    if args.outside:rows+=outside(pred,rd)
    audit(rows)
