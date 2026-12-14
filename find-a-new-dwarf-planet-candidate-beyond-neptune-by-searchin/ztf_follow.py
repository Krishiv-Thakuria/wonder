"""Return to the detection table for photometry and signs on shortlisted paths."""
import argparse,json,time,re
from pathlib import Path
from io import BytesIO
import numpy as np,pandas as pd
from ztf_catalog import cols,query,path
from ztf_sparse import base
from ztf_extra import offsets
from ztf_tracks import site
from ztf_fit import fit,predict
from sky import elements,norm,AS,vec
from orbit import Fit

states=['x','y','z','vx','vy','vz']


def shortlist(i,add_control=False):
    w=base/f'{i:03d}'
    a=pd.read_csv(w/'a.csv.gz')
    h=pd.read_csv(w/'extra.csv.gz')
    d=pd.read_csv(w/'d.csv.gz').set_index('id')
    rows=[]
    for r in h[(h.control==0)&(h.sep<2.5)].itertuples():
        item=a.iloc[r.trial].to_dict()
        item.update(trial=r.trial,other=r.id,sep=r.sep,control=False)
        rows.append(item)
    if add_control:
        # Label only after all positions have been matched and ranked.
        m=pd.read_csv('measurements/ztf-members.csv')
        target=set(m[(m.tile==i)&m.match].id)
        for k,r in a.iterrows():
            if set(r.ids.split())==target:
                item=r.to_dict()
                item.update(trial=k,other='',sep=np.nan,control=True)
                rows.append(item)
    b=pd.DataFrame(rows)
    if not len(b):return b,d.iloc[:0]
    ids=sorted(set(' '.join(b.ids+' '+b.other).split()))
    return b,d.loc[ids].reset_index()


def photometry(ids):
    items=[]
    last=0.
    for j in range(0,len(ids),155):
        g=ids[j:j+155]
        assert all(re.fullmatch('ZTF[0-9]{2}[a-z]{7}',s) for s in g)
        where=','.join("'"+s+"'" for s in g)
        sql=f'SELECT {cols} FROM ztf.detection AS d WHERE d.oid IN ({where})'
        where=path(sql)
        if not where.exists():
            time.sleep(max(0,last+32-time.monotonic()))
            raw=query(sql,2000)
            x=pd.read_csv(BytesIO(raw))
            if 'oid' not in x:raise ValueError(raw[:220])
            x.to_csv(where,index=False)
            last=time.monotonic()
        x=pd.read_csv(where)
        items.append(x)
        print('batch',j,'requested',len(g),'detections',len(x),flush=True)
    x=pd.concat(items,ignore_index=True)
    return x


def measure(d,x):
    z=d.merge(x.rename(columns={'oid':'id'}),on='id',how='left',suffixes=('','_det'))
    z['dt']=abs(z.mjd-z.mjd_det)*86400.
    z['dr']=AS*norm(vec(z.ra,z.dec)-vec(z.ra_det,z.dec_det))
    z=z.sort_values(['dt','dr']).drop_duplicates('id')
    z['V']=z.magpsf+z.fid.map({1:-.43,2:.32,3:.55})
    print('positions',len(d),'matched',sum((z.dt<2)&(z.dr<.5)),'positive',sum(z.isdiffpos==1),flush=True)
    return z


def trial(row,d):
    ids=row.ids.split()+([row.other] if isinstance(row.other,str) and row.other else [])
    x=d.loc[ids].sort_values('mjd')
    f=Fit(x.mjd.values,site,x.ra.values,x.dec.values,.2,epoch=row.epoch).solve(np.array([getattr(row,k) for k in states]))
    el=elements(f.state)
    h=np.median(x.V.values-5*np.log10(el['r']*norm(f.state[:3]-f.obs)))
    ok=(x.dt<2)&(x.dr<.5)&(x.isdiffpos==1)
    data=dict(trial=row.trial,ids=' '.join(ids),n=len(ids),span=np.ptp(x.mjd),
              rms=f.rms,worst=max(norm(f.res)),H=h,dV=np.ptp(x.V),valid=bool(ok.all()),
              **el)
    if el['a']>0 and el['q']>8 and f.rms<.30 and len(x)>=5:
        vals=[]
        for j in x.index:
            a=x.drop(index=j)
            g=fit(a,f,(x.mjd.min()-1,x.mjd.max()+1))
            vals.append(predict(g,x.loc[[j]])[0][0])
        data['hold']=max(vals)
    return data


def report(b,z):
    d=z.set_index('id')
    r=pd.DataFrame([trial(row,d) for row in b.itertuples()])
    w=r[r.n==5]
    keep=w[(w.a>0)&(w.q>8)&(w.rms<.30)]
    print('tests',len(w),'positive',sum(w.valid),'fit',len(keep),'plausible brightness',sum(keep.valid&(keep.dV<1.35)))
    print(r.sort_values('rms')[[s for s in ['trial','n','span','r','q','H','rms','dV','valid','hold'] if s in r]].head(10).round(4).to_string(index=False))
    if any(r.n==4):print('control',r[r.n==4].round(5).to_string(index=False))
    return r


def live(i,add_control):
    b,d=shortlist(i,add_control)
    if not len(b):return
    z=measure(d,photometry(sorted(d.id)))
    w=base/f'{i:03d}'
    b.to_csv(w/'trials.csv',index=False)
    z.to_csv(w/'photometry.csv',index=False)
    r=report(b,z)
    r.to_csv(w/'refit.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tile',type=int,default=1)
    p.add_argument('--control',action='store_true')
    p.add_argument('--saved',action='store_true')
    a=p.parse_args()
    if a.saved:
        prefix=Path('measurements')
        report(pd.read_csv(prefix/'sparse-trials.csv'),pd.read_csv(prefix/'sparse-photometry.csv'))
    else:live(a.tile,a.control)
