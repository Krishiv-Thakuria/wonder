"""Require a fifth night and compare predictions to translated sky positions."""
from ptf_link import *
from ztf_extra import match,offsets,build as make_predictor
from sky import AS,norm,vec,elements,tdb,SYSTEM

def data(i):
    w=sky/f'{i:03d}'
    meta=json.loads((w/'counts.json').read_text())
    a=pd.read_csv(sky/f'{i:03d}.csv.gz')
    if len(a)>meta['cap']:a=a.nsmallest(meta['cap'],'V').sort_values(['mjd','sid']).reset_index(drop=True)
    d=pd.read_csv(w/'pairs.csv.gz') if meta['kept'] else pd.DataFrame()
    if len(d):
        assert (d.ids==[' '.join(s) for s in a.id.to_numpy()[d[keys].values]]).all()
        q=d[cols].to_numpy()
        e=np.sum(q[:,3:]**2,axis=1)-2*SYSTEM/norm(q[:,:3])
        delta=np.ptp(a.V.values[d[keys].values],axis=1)
        d=d[(e<0)&(delta<1.35)].reset_index(drop=True)
    return w,meta,a,d

def fit(a,d,ix,extra):
    idx=np.unique(np.r_[d.loc[ix,keys].values.astype(int),extra])
    q=a.iloc[idx]
    state=d.loc[ix,cols].to_numpy(float)
    epoch=d.epoch.iloc[ix]
    g=Fit(q.mjd,site,q.ra,q.dec,.26,epoch=epoch,limits=(a.mjd.min()-10,a.mjd.max()+10)).solve(state)
    el=elements(g.state)
    if g.rms>.39 or max(norm(g.res))>1.10 or el['a']<=0 or el['q']<7.:return
    return g,el,q

def test(i,fn,cat):
    w,meta,a,d=data(i)
    print('cone',i,len(a),len(d),'of',meta['kept'],flush=True)
    result=dict(tile=i,input=len(d),hits=0,counts=[0]*9,passed=0)
    if not len(d):return result
    q,stats=match(fn,a,d,list(centers())[i],w,2400.,station=site)
    if not len(q):return result
    delta=abs(a.V.to_numpy()[q.member]-np.median(a.V.to_numpy()[d[keys].values[q.trial]],axis=1))
    q=q[(q.sep<1.08)&(delta<1.08)].copy()
    counts=q.groupby('control').trial.nunique().reindex(range(9),fill_value=0)
    print('extra',i,len(q),'shifted trials',counts.tolist(),flush=True)
    result.update(hits=len(q),counts=counts.tolist())
    if not len(q):return result
    q.to_csv(w/'fifth.csv.gz',index=False)
    p=q[q.control==0]
    by=p.groupby('trial').size().sort_values(ascending=False)
    used=[]
    rows=[]
    groups=[]
    for j in by.index:
        if (ROOT/'halt').exists() or (sky/'stop').exists():raise RuntimeError('halt')
        idx=set(d.loc[j,keys].values.astype(int))
        u=p[p.trial==j].sort_values('sep').copy()
        u['utc']=a.mjd.values[u.member]
        u=u.drop_duplicates('utc')
        cand=idx.union(u.member)
        if any(len(cand&h)>=max(4,len(cand)*.76) for h in used):continue
        try:y=fit(a,d,j,u.member.values)
        except (ValueError,np.linalg.LinAlgError):continue
        if y is None:continue
        g,e,z=y
        if z.mjd.astype(int).nunique()<5:continue
        used.append(set(z.index))
        r=z.iloc[len(z)//2]
        nm,sep=cat.near(r.mjd,site,r.ra,r.dec,1)[0]
        num=len(rows)
        v=z.V.median()
        rows.append(dict(tile=i,case=num,trial=j,n=len(z),days=z.mjd.astype(int).nunique(),span=np.ptp(z.mjd),
                    epoch=g.epoch,rms=g.rms,nearest=nm,dist=sep,V=v,H=v-10*np.log10(e['r']),**e,**dict(zip(cols,g.state))))
        groups.append(z.assign(case=num,tile=i,seed=z.index.isin(idx),resid=norm(g.res)))
        print('solution',i,num,len(z),z.mjd.astype(int).nunique(),round(g.rms,3),round(e['r'],2),nm,sep,flush=True)
    if rows:
        pd.DataFrame(rows).to_csv(w/'confirmed.csv',index=False)
        pd.concat(groups,ignore_index=True).to_csv(w/'used.csv',index=False)
    result['passed']=len(rows)
    return result

def loop(stop,minutes):
    fn=make_predictor(sky)
    cat=Catalog()
    end=time.monotonic()+60*minutes
    while True:
        for i in range(stop):
            if (ROOT/'halt').exists() or (folder/'stop').exists() or (sky/'stop').exists():return
            w=sky/f'{i:03d}'
            if not (w/'counts.json').exists() or (w/'done.json').exists():continue
            res=test(i,fn,cat)
            (w/'done.json').write_text(json.dumps(res))
        if time.monotonic()>=end:return
        time.sleep(39)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=28)
    p.add_argument('--minutes',type=float,default=0.)
    a=p.parse_args()
    loop(a.stop,a.minutes)
