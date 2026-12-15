"""Blind SkyMapper four-date paths, gravitational fits, then independent dates."""
import argparse,time,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from skyfields import fields,filtered,file,get,root,DATA,site
from ztf_tracks import match,build,groups,keys
from ztf_sparse import seasons
from orbit import Fit
from known import Catalog
from sky import vec,norm,AS,elements,basis,unit
from ztf_controls import shifts
from proximity import state

out=root/'tracks'


def prepare(d):
    d=d[(d.ngood>0)&(d['flags']<4)&(d.rms_epoch<.22)].copy()
    d['fixed']=d[['gaia_dr3_dist1','ps1_dr1_dist','ls_dr9_dist','nsc_dr2_dist']].min(axis=1)
    d=d[d.fixed.fillna(99)>.9].copy()
    mags=d[['g_psf','r_psf','i_psf','z_psf']].values+np.array([-.43,.30,.54,.68])
    d['V']=pd.DataFrame(mags).median(axis=1).values
    d=d[d.V.between(15,22.5)].copy()
    d=d.rename(columns={'mean_epoch':'mjd','raj2000':'ra','dej2000':'dec'})
    d['id']='SM'+d.object_id.astype(str)
    d=d.sort_values(['mjd','ra','id']).reset_index(drop=True)
    assert d.id.is_unique
    ij=cKDTree(vec(d.ra,d.dec)).query_pairs(1.3/AS,output_type='ndarray')
    rm=np.unique(ij[abs(d.mjd.values[ij[:,0]]-d.mjd.values[ij[:,1]])>.6])
    return d.drop(index=rm).reset_index(drop=True)


def solve(d,limits,previous=None):
    f=Fit(d.mjd.values,site,d.ra.values,d.dec.values,.20,limits=limits,
          epoch=None if previous is None else previous.epoch)
    return f.solve(f.initial(d.r0.median()) if previous is None else previous.state)


def test(v,a,cat,center):
    limits=(a.mjd.min()-1,a.mjd.max()+1)
    f=solve(v,limits)
    e=elements(f.state)
    rec=dict(rms=f.rms,maxerr=max(norm(f.res)),**e)
    if e['a']<=0 or e['q']<8 or f.rms>.4:return rec
    y=a[abs(a.mjd.values[:,None]-v.mjd.values).min(axis=1)>.55]
    if len(y):
        t,ix=np.unique(y.mjd,return_inverse=True)
        rd,c,_=f.predict(t,site)
        pos=vec(*rd.T)
        truth=vec(y.ra,y.dec)
        err=norm(pos[ix]-truth)*AS
        m=y[(err<1.5)&(abs(y.V-v.V.median())<1.35)]
        b=basis(pos)[:,:2]
        off=[]
        for xy in shifts:
            p=unit(pos+np.einsum('i,nij->nj',xy,b)/AS)
            off.append(int(sum((norm(p[ix]-truth)*AS<1.5)&(abs(y.V-v.V.median())<1.35))))
        rec.update(hits=len(m),shifted=off,extra=' '.join(m.id))
        if len(m):
            w=pd.concat([v,m]).sort_values('mjd')
            g=solve(w,limits,f)
            rec.update(joint=g.rms,extent=np.ptp(w.mjd),seasons=len(np.unique(seasons(w.mjd,center[0]))))
            if g.rms<.30 and elements(g.state)['q']>8 and elements(g.state)['a']>0:v,f=w,g
    z=v.iloc[len(v)//2]
    name,near=cat.near(z.mjd,site,z.ra,z.dec,1)[0]
    rec.update(nearest=name,approx=near,used=' '.join(v.id),epoch=f.epoch,state=f.state.tolist())
    if near<1200:
        k=np.flatnonzero(cat.name==name)[0]
        h=Fit(v.mjd.values,site,v.ra.values,v.dec.values,.20,epoch=cat.t[k])
        delta=norm(h.evaluate(state(cat,k),h.t,h.obs)[0]-h.v)*AS
        rec.update(catmax=max(delta),catrms=np.sqrt(np.mean(delta**2)))
    if len(v)>=5 and len(v)<=25:
        errs=[]
        for r in v.itertuples():
            tr=v[abs(v.mjd-r.mjd)>.55]
            if len(tr)<4:continue
            g=solve(tr,limits,f)
            rd=g.predict(np.array([r.mjd]),site)[0]
            errs.append(AS*norm(vec(*rd[0])-vec(r.ra,r.dec)))
        if errs:rec['hold']=max(errs)
    return rec


def scan(r,f,cat):
    start=time.monotonic()
    raw=get(filtered(r),200000)
    d=prepare(raw)
    w=out/f'{r.tile:03d}'
    w.mkdir(exist_ok=True,parents=True)
    print('tile',r.tile,len(raw),len(d),flush=True)
    if not 4<=len(d)<=36000:raise ValueError('outside current limits')
    center=(r.ra,r.dec)
    a,q,n=match(f,d,center,140.,w,station=site)
    v=a.iloc[q.member].reset_index(drop=True)
    v['group']=q.group
    v['support']=q.support
    v['r0']=1./q.g
    rec=[]
    for k,g in v.groupby('group'):
        for select,x in [('all',g),('core',g[g.support>=2])]:
            if select=='core' and (len(x)<4 or len(x)==len(g)):continue
            b=dict(group=k,selection=select,ids=' '.join(x.id),V=x.V.median(),spread=np.ptp(x.V),span=np.ptp(x.mjd),n=len(x))
            try:b.update(test(x,a,cat,center))
            except (ValueError,OverflowError,np.linalg.LinAlgError) as e:b['error']=str(e)[:90]
            print('group',r.tile,k,select,len(x),round(b.get('r',0),1),round(b.get('rms',99),3),
                  b.get('hits'),b.get('hold'),b.get('nearest'),b.get('catmax'),flush=True)
            rec.append(b)
    v.to_csv(w/'groups.csv',index=False)
    u=set(' '.join([x.get('extra','') for x in rec]).split())
    a[a.id.isin(u)].to_csv(w/'extra.csv',index=False)
    stats=dict(tile=r.tile,raw=len(raw),kept=len(d),total=n.tolist(),groups=v.group.nunique(),tested=rec)
    path=w/'stats.tmp'
    path.write_text(json.dumps(stats,default=lambda z:z.item()))
    path.replace(w/'stats.json')
    print('done',r.tile,n.tolist(),len(rec),round(time.monotonic()-start,2),flush=True)


def run(minutes):
    table=fields()
    f=build(out)
    end=time.monotonic()+minutes*60
    cat=Catalog()
    failed=set()
    while True:
        for r in table.itertuples():
            if (root/'stop').exists() or (DATA/'epoch/halt').exists():return
            if not file(filtered(r)).exists() or (out/f'{r.tile:03d}'/'stats.json').exists() or r.tile in failed:continue
            try:scan(r,f,cat)
            except (ValueError,RuntimeError) as e:
                print('fail',r.tile,str(e)[:120],flush=True)
                failed.add(r.tile)
        if time.monotonic()>end:return
        time.sleep(42)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    run(p.parse_args().minutes)
