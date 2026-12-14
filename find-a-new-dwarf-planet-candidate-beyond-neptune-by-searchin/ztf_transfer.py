"""Predict singleton alerts from observations spanning less than one night."""
from pathlib import Path
import json,argparse
import numpy as np,pandas as pd
from ztf_nightly import grid,query,positions,get,dest
from ztf_controls import recover,truth,names,shifts
from ztf_sweep import objects,controls
from ztf_fit import join,rms,fit,site,predict
from sky import AS,vec,norm,unit,basis,elements
from known import Catalog

samples=Path('measurements')


def transfer(i,a,b):
    selected=recover(a)
    if not len(selected):return None,None
    # The strongest supported path per field. No catalog membership is
    # used in selecting the training positions or predicting singletons.
    d,f=join(selected.sort_values('mjd'))
    b=b.copy()
    assert not (set(d.id)&set(b.id))
    t,ix=np.unique(b.mjd.values,return_inverse=True)
    f=fit(d,f,(min(t)-2,max(t)+2))
    rd,c,_=f.predict(t,site)
    v=vec(*rd.T)
    u=vec(b.ra,b.dec)
    b['sep']=norm(v[ix]-u)*AS
    b['sigma']=np.sqrt(np.maximum(np.linalg.eigvalsh(c)[:,1],0))[ix]
    b['newdate']=~b.mjd.astype(int).isin(d.mjd.astype(int))
    hit=b.sep<1.25
    frame=basis(v)[:,:2,:]
    zeros=[]
    for xy in shifts:
        p=unit(v+np.einsum('i,nij->nj',xy,frame)/AS)
        zeros.append(int(sum(norm(p[ix]-u)*AS<1.25)))
    elem=elements(f.state)
    stats=dict(tile=i,linked=d.group.nunique(),positions=len(d),nights=d.mjd.astype(int).nunique(),
               span=np.ptp(d.mjd),r=elem['r'],q=elem['q'],rms=f.rms,maxerr=max(norm(f.res)),
               singles=len(b),hit=sum(hit),new=sum(hit&b.newdate),dates=b.mjd[hit&b.newdate].astype(int).nunique(),
               hold=rms(b.sep[hit]) if hit.any() else np.nan,shifted=sum(zeros))
    print('result',stats,flush=True)
    d=d.assign(tile=i,epoch=f.epoch,**dict(zip(['x','y','z','vx','vy','vz'],f.state)))
    return stats,(d,b[hit].assign(tile=i))


def live(stop):
    cat=Catalog()
    rows=[];train=[];test=[]
    for i in range(stop):
        w=dest/f'{i:03d}'
        if not (w/'stats.json').exists():continue
        stats=json.loads((w/'stats.json').read_text())
        m=pd.read_csv(w/'members.csv')
        a=positions(get(query(*grid()[i])))
        sep,offset=truth(cat,i,a)
        same=sep<1.25
        stats['target']=names[i]
        stats['target_positions']=int(sum(same))
        stats['target_grouped']=int(a.id[same].isin(m.id).sum())
        stats['quartets']=stats.pop('sets')[-1]
        x=get(objects(*controls[i])).rename(columns={'meanra':'ra','meandec':'dec','oid':'id','firstmjd':'mjd'})
        assert (x.ndet==1).all()
        result,sets=transfer(i,m,x)
        if result:
            t,b=sets
            stats.update(result)
            stats['trained_target']=int(t.id.isin(a.id[same]).sum())
            train.append(t)
            test.append(b)
        rows.append(stats)
        print('field',i,stats['target'],stats['target_positions'],stats['target_grouped'],flush=True)
    pd.DataFrame(rows).to_csv(dest/'tests.csv',index=False)
    if train:
        pd.concat(train).to_csv(dest/'train.csv',index=False)
        pd.concat(test).to_csv(dest/'test.csv',index=False)


def replay():
    train=pd.read_csv(samples/'nightly-train.csv')
    test=pd.read_csv(samples/'nightly-test.csv')
    results=pd.read_csv(samples/'nightly-tests.csv')
    for i,d in train.groupby('tile'):
        d=d.sort_values('mjd')
        b=test[test.tile==i].copy()
        r=results[results.tile==i].iloc[0]
        assert not set(d.id)&set(b.id) and min(d.ndet)>1 and max(b.ndet)==1
        from orbit import Fit
        st=d.iloc[0][['x','y','z','vx','vy','vz']].values.astype(float)
        f=Fit(d.mjd.values,site,d.ra.values,d.dec.values,.2,epoch=d.epoch.iloc[0],limits=(58000,61600)).solve(st)
        sep,unc=predict(f,b)
        assert len(d)==r.positions and len(b)==r.hit
        assert int(sum(~b.mjd.astype(int).isin(d.mjd.astype(int))))==r.new
        np.testing.assert_allclose(sep,b.sep,atol=1.e-4)
        np.testing.assert_allclose([f.rms,rms(sep)],[r.rms,r.hold],atol=1.e-5)
        print(i,len(d),len(b),f.rms,rms(sep))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--stop',type=int,default=6)
    a=p.parse_args()
    if a.live:live(a.stop)
    else:replay()
