"""Audit extra ZTF associations using independent exposures and SkyBoT."""
import argparse,time
import numpy as np,pandas as pd
from ztf_blind import output,fields
from ztf_sample import objects,get
from ztf_extra import site,cols
from season_identify import lookup,hits
from orbit import Fit
from sky import AS,norm,vec,basis,elements
from known import Catalog,intersections


def test(i,trial,remote):
    w=output/f'{i:03d}'
    z=pd.read_csv(w/'refits.csv')
    y=z[z.trial==trial].iloc[0]
    s=pd.read_csv(w/'seeds.csv.gz').iloc[trial]
    d=pd.read_csv(w/'members.csv').set_index('id').loc[y.ids.split()].sort_values('mjd').reset_index()
    raw=get(objects(*fields()[i])).rename(columns={'firstmjd':'mjd','meanra':'ra','meandec':'dec'})
    f=Fit(d.mjd.values,site,d.ra.values,d.dec.values,.20,epoch=s.epoch,limits=(58000,61600)).solve(s[cols].to_numpy(dtype=float))
    print('orbit',elements(f.state),'rms',f.rms,flush=True)
    cat=Catalog()
    for row in d.itertuples():
        m=raw[(abs(raw.mjd-row.mjd)<.16)&(raw.oid!=row.oid)].copy()
        m['dt']=24*(m.mjd-row.mjd)
        o=vec(row.ra,row.dec)
        xy=(vec(m.ra,m.dec)-o)@basis(o)[:2].T*AS
        m['sep']=norm(xy)
        dr=xy/np.where(abs(m.dt.to_numpy())>.001,m.dt.to_numpy(),np.nan)[:,None]
        m['east'],m['north']=dr.T
        use=m[(m.sep<100)&(m.sep<100*abs(m.dt))&(abs(m.dt)>.025)].nsmallest(3,'sep')
        print(row.oid,cat.near(row.mjd,site,row.ra,row.dec,1),len(use),flush=True)
        if len(use):print(use[['oid','dt','sep','east','north','diffpos']].round(4).to_string(index=False),flush=True)
    a=raw[~raw.oid.isin(d.oid)].copy()
    t,ix=np.unique(a.mjd,return_inverse=True)
    p,c,_=f.predict(t,site)
    a['error']=norm(vec(*p.T)[ix]-vec(a.ra,a.dec))*AS
    a['sigma']=np.sqrt(np.maximum(np.linalg.eigvalsh(c)[:,1],0))[ix]
    print('other dates',a.nsmallest(4,'error')[['oid','mjd','diffpos','error','sigma']].round(4).to_string(index=False),flush=True)
    a.nsmallest(25,'error').to_csv(w/f'nearest-{trial}.csv',index=False)
    x=intersections(f.state,f.epoch).sort_values('sep')
    print('archive',x.head(5).round(4).to_string(index=False),flush=True)
    h=output/'skybot'
    h.mkdir(exist_ok=True)
    if remote:
        for row in d.itertuples():
            if (h/(row.id+'.txt')).exists():continue
            try:lookup(row,h,station=site)
            except Exception as err:
                print(type(err).__name__,str(err)[:110],flush=True)
                break
            print('checked',row.id,flush=True)
            if len(hits(d,h))>=2:break
            time.sleep(12)
    print('matches',hits(d,h),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('trial',type=int)
    p.add_argument('--remote',action='store_true')
    a=p.parse_args()
    test(a.tile,a.trial,a.remote)
