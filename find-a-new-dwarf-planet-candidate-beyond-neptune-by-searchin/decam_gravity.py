"""Compare predictions from three measured motions with each fourth-visit detection."""
from decam_fourth import *
from parallax_omit import omit
def hits():
    files=sorted(out.glob('*-four.csv.gz'))
    a=pd.concat([pd.read_csv(f).assign(field=f.name.split('-four')[0]) for f in files],ignore_index=True)
    return a.sort_values('sep').drop_duplicates(['trial','id','control']).sort_values(['trial','mjd','id']).reset_index(drop=True)
def targets(j,seeds,raw,more):
    s=seeds.loc[j]
    d=raw[raw.uid.isin(list(map(int,s.ids.split())))].copy()
    q=more[(more.trial==j)&(more.control==0)].copy()
    return s,d,q
def hold(f,d):
    rd,c,_=f.predict(d.mjd.to_numpy(),d.code.to_numpy())
    delta=AS*norm(vec(*rd.T)-vec(d.ra,d.dec))
    return max(delta),max(np.sqrt(np.linalg.eigvalsh(c)[:,1]))
def fitcase(s,b,y,g):
    f=solve(b,s,g)
    row=y.assign(source=y.id,origin='NSC',code='W84',uid=-1,name=y.id)[b.columns]
    predicted,sigma=hold(f,row)
    q=pd.concat([b,row],ignore_index=True).sort_values('mjd')
    q['night']=q.mjd.astype(int)
    u=s.copy()
    u[cols]=f.state
    joint=solve(q,u,g)
    e=elements(joint.state)
    v=chi2.sf(joint.chi2,len(q)*2-6)
    est=np.nanmedian(q.V-5*np.log10(e['r']*norm(joint.state[:3]-joint.obs)))
    info=dict(trial=s.name,n=len(q),days=np.ptp(q.mjd),nights=q.night.nunique(),confirm=' '.join(y.id),first=f.rms,
            miss=predicted,sigma=sigma,H=est,p=v,rms=joint.rms,largest=max(norm(joint.res)),dV=np.nanmax(q.V)-np.nanmin(q.V),
            epoch=joint.epoch,**dict(zip(cols,joint.state)),**e)
    if e['a']>0 and (v>.0001 or joint.rms<.28):
        result=[]
        u[cols]=joint.state
        for night,part in q.groupby('night'):
            train=q[q.night!=night]
            try:
                m=solve(train,u,g)
                a,c=hold(m,part)
            except (ValueError,np.linalg.LinAlgError):a,c=1e8,np.nan
            result.append(a)
        info['worst']=max(result)
        print('test',s.name,len(q),s.codes,'r H RMS miss worst',np.round([e['r'],est,joint.rms,predicted,max(result)],3),flush=True)
    return info
def run():
    g=Gravity(49000.,61800.)
    raw=pd.read_csv(out/'measurements.csv',dtype={'source':str,'code':str})
    a=pd.read_csv(out/'seeds.csv.gz')
    q=hits()
    print('controls',q.groupby('control').size().to_list(),'strong',q[(q.sep<.55)&(q.dv<.85)].groupby('control').size().to_list(),flush=True)
    used=set()
    for f in out.glob('eval-*.csv'):
        v=pd.read_csv(f)
        for r in v.itertuples():used.add((r.trial,r.confirm))
    results=[]
    for j in q[q.control==0].sort_values('sep').trial.unique():
        if (ROOT/'halt').exists() or (out/'halt').exists():break
        s,b,y=targets(j,a,raw,q)
        groups=[y.loc[[k]] for k in y.index]
        if len(y)>1 and y.expnum.is_unique:groups.insert(0,y)
        for z in groups:
            if (j,' '.join(z.id)) in used:continue
            try:info=fitcase(s,b,z,g)
            except (ValueError,np.linalg.LinAlgError) as exc:
                print('error',j,str(exc)[:80],flush=True)
                continue
            results.append(info)
            if len(results)%20==0:print('tested',len(results),flush=True)
    print('finished',len(results),flush=True)
    if results:pd.DataFrame(results).to_csv(out/f'eval-{len(used):05d}.csv',index=False)
if __name__=='__main__':run()
