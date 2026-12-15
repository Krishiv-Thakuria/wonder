"""Search DECaPS2 single-epoch objects and check the time convention against NSC."""
from decaps_query import *
from north_fields import all_visits
from sky import AS,vec,norm
from scipy.spatial import cKDTree
import numpy as np
import argparse

bands='grizy'
def query(ra,dec,radius):
    m=[f'mean_mag_{b}' for b in bands]
    fields=['obj_id','ra','dec','epochmean','epochrange','ndet','ndet_ok']+m
    for field in ['fracflux_avg','rchi2_avg','snr_avg','qf_avg']:
        fields+= [f'{field}_{b}' for b in bands]
    mask=' or '.join(f'({k} between 16 and 22.95 and fracflux_avg_{b}>0.42 and snr_avg_{b}>6.0)' for k,b in zip(m,bands))
    sql='select '+','.join(fields)+f' from decaps_dr2.object where q3c_radial_query(ra,dec,{ra:.8f},{dec:.8f},{radius:.7f}) and ndet+0=1 and ndet_ok+0=1 and ('+mask+')'
    return sql
def load(center):
    a=get(query(*center))
    if not len(a):return a
    assert (a.ndet==1).all() and max(abs(a.epochrange))<1e-5
    b=a[[f'mean_mag_{k}' for k in bands]].values
    j=np.argmin(np.where(np.isfinite(b)&(b>0),b,np.inf),axis=1)
    d=a[['obj_id','ra','dec','epochmean']].copy()
    d['id']='C'+a.obj_id.astype(str)
    d['filter']=np.array(list(bands))[j]
    d['mag']=b[np.arange(len(b)),j]
    d['V']=d.mag+np.array([-.44,.31,.58,.72,.76])[j]
    for name in ['fracflux_avg','rchi2_avg','snr_avg','qf_avg']:
        d[name]=a[[f'{name}_{k}' for k in bands]].values[np.arange(len(b)),j]
    return d.sort_values(['epochmean','id']).drop_duplicates('id').reset_index(drop=True)
def join(d,ex):
    b=ex.sort_values('mjd').reset_index(drop=True)
    t=b.mjd.values
    j=np.searchsorted(t,d.epochmean.to_numpy()).clip(1,len(b)-1)
    j-=abs(t[j-1]-d.epochmean.to_numpy())<abs(t[j]-d.epochmean.to_numpy())
    y=b.iloc[j].reset_index(drop=True)
    out=d.assign(dt=(d.epochmean-y.mjd)*86400,sep=AS*norm(vec(d.ra,d.dec)-vec(y.ra,y.dec))/3600,
                 expnum=y.expnum,exptime=y.exptime,band=y['filter'],start=y.mjd)
    return out
def summary(center):
    d=load(center)
    if not len(d):
        print(center,'empty',flush=True)
        return
    z=join(d,all_visits())
    print(center,'N',len(z),'dates',z.epochmean.astype(int).nunique(),'epochs',z.epochmean.nunique(),flush=True)
    print(z.groupby('epochmean').agg(n=('id','size'),band=('filter','first'),nsc=('band','first'),dt=('dt','median'),exp=('exptime','first'),sep=('sep','median')).nlargest(16,'n').round(4).to_string())
if __name__=='__main__':summary((257.977,-29.144,.037))
