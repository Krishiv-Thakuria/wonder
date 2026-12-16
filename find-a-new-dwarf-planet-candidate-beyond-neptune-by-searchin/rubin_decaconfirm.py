"""Refit additional-night predictions, screen for stationary sources and test support."""
from rubin_decafit import *
from decam_angularmodels import proximity,retrieve
def extra(w,name):
    if name.startswith('r'):
        b=pd.read_csv(out/'clusters.csv.gz').set_index('cluster').loc[int(name[1:])]
        x=pd.read_csv(out/'exposures.csv.gz').set_index('key').loc[list(map(int,b['keys'].split()))]
        return x.assign(mjd=x.utc,code='X05')
    d=pd.read_csv(w/'observations.csv.gz')
    z=d[d.objectid==name]
    if len(z):return z
    for f in sorted(out.glob('*/measure.csv.gz')):
        m=pd.read_csv(f)
        m=m[m.objectid==name]
        if not len(m):continue
        ex=all_visits()
        t=timed(m[m.exposure.isin(ex.exposure)],ex)
        t['ratio']=t.fwhm/ex.set_index('exposure').fwhm.loc[t.exposure].to_numpy()
        return t.assign(code='W84')
def refit(label,trials=None,live=False):
    p=out/label
    q=pd.read_csv(p/'hits.csv')
    m=q[q.control==0].copy()
    if trials:m=m[m.trial.isin(trials)]
    d,a,b=inputs_for(p)
    b['measurement_id']=b.measurement_id.astype('string')
    seen=pd.read_csv(p/'published.csv')
    prior=dict(zip(seen.cluster,seen.label))
    t=d.set_index('trial')
    frames=[]
    summary=[]
    g=Gravity(55000.,62000.)
    for h in m.itertuples():
        if stop():return
        r=t.loc[h.trial].copy()
        r['trial']=h.trial
        y=a[a.objectid==r.id].assign(id=r.id)
        z=b[b.group==r.rubin].assign(id='r'+str(r.rcluster))
        v=extra(p,h.id)
        if v is None:
            print('need',h.id,flush=True)
            continue
        if 'measurement_id' in v:v['measurement_id']=v.measurement_id.astype('string')
        f,base=fit(r,y,z,g)
        u,c,_=f.predict(v.mjd,v.code.to_numpy())
        err=AS*norm(vec(v.ra,v.dec)-vec(*u.T))
        merged=pd.concat([y,z,v.assign(id=h.id)],ignore_index=True).sort_values('mjd')
        assert not merged.duplicated(['mjd','code']).any()
        test=Fit(merged.mjd,merged.code.to_numpy(),merged.ra,merged.dec,merged.sig,epoch=f.epoch)
        test.g=g
        test.solve(f.state)
        el=elements(test.state)
        merged['trial']=h.trial
        merged['extra']=h.id
        merged['offset']=norm(test.res)
        frames.append(merged)
        summary.append(dict(trial=h.trial,seed=r.key,held=h.id,code=h.code,previous=prior.get(r.rcluster,''),
            gap=h.gap,n=len(merged),maxpre=max(err),rms=test.rms,maxpost=max(norm(test.res)),
            p=chi2.sf(test.chi2,2*len(merged)-6),q=el['q'],e=el['e'],r=el['r'],inc=el['inc'],
            H=merged.V.median()-5*np.log10(el['r']*norm(test.state[:3]-test.obs).mean())))
    if not summary:return
    c=pd.DataFrame(summary)
    z=pd.concat(frames,ignore_index=True)
    print(c.round(4).head(24).to_string(index=False),flush=True)
    if not trials:
        c.to_csv(p/'joint.csv',index=False)
        z.to_csv(p/'joint-obs.csv.gz',index=False)
    if live:
        x=z.groupby('id')[['mjd','ra','dec','V']].mean().reset_index()
        h=hashlib.sha256(' '.join(x.id).encode()).hexdigest()[:12]
        path=p/('ls-'+h+'.csv')
        tab=proximity(x,retrieve(x,path))
        print(tab[['id','V','sep','type','bands5','extended']].round(3).to_string(index=False),flush=True)
        tab.to_csv(p/('stationary-'+h+'.csv'),index=False)
    return c,z
if __name__=='__main__':refit(sys.argv[1],live='--live' in sys.argv)
