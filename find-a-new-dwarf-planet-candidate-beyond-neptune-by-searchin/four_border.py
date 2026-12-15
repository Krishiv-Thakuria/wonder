"""Verify conic forecasts across field boundaries with gravitational fits."""
from four_cross import *
from sky import elements
def review(which):
    folder=cross/which
    b=pd.read_csv(cross/f'{which}-paths.csv.gz')
    x=pd.read_csv(cross/f'{which}-source.csv.gz')
    logs=[]
    hits=[]
    for flag in sorted(folder.glob('*/done.json')):
        t=json.loads(flag.read_text())
        logs.append(dict(target=flag.parent.name,n=t['n'],**{f'test{j}':v for j,v in enumerate(t['predictions'])},**{f'hit{j}':v for j,v in enumerate(t['hits'])}))
        p=flag.parent/'hits.csv'
        if not p.exists():continue
        z=pd.read_csv(p)
        z=z[(z.control==0)&(z.dv<1.12)]
        if len(z):hits.append(z.assign(target=flag.parent.name))
    a=pd.DataFrame(logs)
    print(which,len(a),len(b),a.drop(columns='target').sum().to_dict(),flush=True)
    if not hits:return
    h=pd.concat(hits,ignore_index=True).sort_values('sep').drop_duplicates(['src','id'])
    results=[]
    visits=[]
    for src,u in h.groupby('src'):
        r=b.loc[src]
        seed=x.loc[r[keys].to_numpy(int)].copy()
        assert set(seed.id)==set(r.ids.split())
        initial=fit(seed,r)
        u=u[~u.id.isin(seed.id)].copy()
        if not len(u):continue
        rd,c,_=initial.predict(u.mjd.to_numpy(),site)
        u['pred_miss']=AS*norm(vec(*rd.T)-vec(u.ra,u.dec))
        u['pred_err']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        for _,item in u.iterrows():
            d=pd.concat([seed,pd.DataFrame([item])],ignore_index=True)
            if d.mjd.astype(int).nunique()!=5:continue
            case=len(results)
            try:
                f=fit(d,r)
                el=elements(f.state)
                if el['q']<5 or el['a']<=0 or f.rms>.46:continue
                res=norm(f.res)
                hold=[]
                for j in d.index:
                    g=fit(d.drop(j),r)
                    p,c,_=g.predict([d.mjd[j]],site)
                    hold.append(AS*norm(vec(*p[0])-vec(d.ra[j],d.dec[j])))
            except (ValueError,np.linalg.LinAlgError):continue
            result=dict(case=case,trial=src,source=r.field,target=item.target,rms=f.rms,nights=5,year=len(np.unique(seasons(d.mjd,d.ra.iloc[0]))),
                   outside=item.outside,epoch=r.epoch,worst=max(hold),pred=item.pred_miss,sigma=item.pred_err,
                   V=d.V.median(),H=d.V.median()-10*np.log10(el['r']),dV=np.ptp(d.V),**el,**dict(zip(cols,f.state)))
            results.append(result)
            visits.append(d[['id','ra','dec','mjd','expnum','V']].assign(case=case,residual=res,hold=hold))
    if not results:return
    z=pd.DataFrame(results)
    print('accepted',len(z))
    print(z.sort_values('rms')[['case','source','target','r','V','H','rms','dV','worst','pred','outside']].round(4).head(9).to_string(index=False),flush=True)
    print('best hold',z.nsmallest(3,'worst')[['case','r','rms','dV','worst']].round(3).to_dict('records'),flush=True)
    z.to_csv(cross/f'{which}-fit.csv',index=False)
    pd.concat(visits,ignore_index=True).to_csv(cross/f'{which}-visits.csv',index=False)
    a.to_csv(cross/f'{which}-log.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--which',default='edge')
    review(p.parse_args().which)
