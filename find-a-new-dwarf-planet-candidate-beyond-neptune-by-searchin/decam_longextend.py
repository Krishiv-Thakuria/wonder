"""Carry the measured speed uncertainty into the search for more nights."""
from decam_longstay import area,all_visits,timed,measure,nsc,write,requests
from decam_slowbound import constrained
from decam_angularneighbors import query
from decam_endpoint import *
import time
def selected():
    x=pd.concat([pd.read_csv(f).assign(field=f.parent.name) for f in sorted(area.glob('*/checked.csv'))])
    return x[((x.worst>3.)|x.worst.isna())&(x.sig>5)&(x.n>=6)&(x.id!='106231_13010')].sort_values('hmin')

def prepare(r,ex):
    w=area/r.field
    p=w/r.id
    p.mkdir(exist_ok=True)
    m=pd.read_csv(w/'measure.csv.gz')
    x=timed(m[m.objectid==r.id],ex)
    x.to_csv(p/'motion.csv',index=False)
    v=constrained(x,29.,500.,470,17)
    v=v[v.delta<11.]
    s=v.iloc[np.linspace(0,len(v)-1,min(640,len(v)),dtype=int)]
    s.to_csv(p/'family.csv',index=False)
    t=x.mjd.mean()
    e=ex[(abs(ex.mjd-t)<58)&(abs(ex.mjd-t)>.5)&(AS*norm(vec(ex.ra,ex.dec)-vec(r.ra,r.dec))<11000)].copy()
    e['mid']=e.mjd+e.exptime/172800.
    e['night']=(e.mid-.6).astype(int)
    e['limitV']=e.depth95+e['filter'].str.lower().map({'g':-.43,'r':.3,'i':.54,'z':.68,'vr':.1})
    d=e[(e.limitV>x.V.median()-1.1)&~e.night.isin((x.mjd-.6).astype(int))].copy()
    print(r.field,r.id,len(x),'range',round(s.r.min(),1),round(s.r.max(),1),'visits',len(d),flush=True)
    if len(d)==0:return
    v=predict(s[statecols].to_numpy(),tdb(d.mid.to_numpy())-s.epoch.iloc[0],observer(d.mid.to_numpy(),'W84'))[0]
    ctr=unit(v.mean(axis=0))
    d['pad']=AS*norm(v-ctr).max(axis=0)+4.
    d['pra'],d['pdec']=lonlat(ctr)
    d['frac']=(AS*norm(v-vec(d.ra,d.dec))<3960).mean(axis=0)
    d=d[d.frac>0].copy()
    d['gap']=abs(d.mid-t)
    d=d.sort_values('gap')
    total=d.groupby('night',sort=False)['pad'].max().pow(2).cumsum()
    d=d[d.night.isin(total[total<3900000].head(19).index)]
    print(d.groupby('night').agg({'expnum':'size','frac':'mean','pad':'max','gap':'min'}).round(2).to_string(),flush=True)
    if len(d):d.to_csv(p/'plan.csv',index=False)

def stop():return (ROOT/'halt').exists() or (area/'stop').exists()
def collect(r):
    p=area/r.field/r.id
    if not (p/'plan.csv').exists():return
    d=pd.read_csv(p/'plan.csv')
    x=pd.read_csv(p/'motion.csv')
    f=p/'others.csv.gz'
    if not f.exists():
        if stop():return
        sql=query(d).replace('ndet<48','ndet<185')
        b=nsc(sql,timeout=195)
        if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=25000:raise ValueError(b[:75])
        write(f,b)
        time.sleep(95)
    a=pd.read_csv(f)
    if not len(a):return
    j=abs(a.mjd.to_numpy()[:,None]-d.mjd.to_numpy()).argmin(axis=1)
    mid=a.mjd+d.exptime.to_numpy()[j]/172800.
    u=score(x,a.assign(mid=mid,code='W84'),1/np.linspace(1/28.,1/530.,900))
    u.to_csv(p/'endpoints.csv',index=False)
    q=u[u.loss<14.].copy()
    q['rank']=q.loss-2.4*np.log(q.ndet)
    q=q.sort_values('rank').head(162)
    q=q[q.ndet.cumsum()<2900]
    print(r.field,r.id,'catalog',len(u),'loss<9',sum(u.loss<9),'selected',len(q),'multi',sum(q.ndet>1),flush=True)
    if not len(q) or stop():return
    w=p/'broad'
    w.mkdir(exist_ok=True)
    live=not (w/'measure.csv.gz').exists()
    a=measure(q,w)
    if live:time.sleep(103)
    if a is None:raise SystemExit
def run():
    ex=all_visits()
    records=selected()
    for r in records.itertuples():
        if stop():return
        prepare(r,ex)
    for r in records.itertuples():
        if stop():return
        try:collect(r)
        except (requests.RequestException,ValueError) as e:
            print('lookup',str(e)[:75],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(143)
if __name__=='__main__':run()
