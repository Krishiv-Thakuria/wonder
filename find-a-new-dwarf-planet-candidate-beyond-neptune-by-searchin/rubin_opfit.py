"""Combine overlapping four-date hypotheses, refit and hold out each date."""
from rubin_oplinks import *
from orbit import Fit
from rubin_audit import analyze,geometry
from types import SimpleNamespace


def merge(a):
    pools=[]
    for row in a.fillna({'extra':''}).sort_values(['more','rms'],ascending=[False,True]).itertuples():
        ids=set((row.ids+' '+row.extra).split())
        if any(len(ids&g)>=min(3,len(ids)-1) for g in pools):continue
        pools.append(ids)
        yield row,ids


def fit(d,st,epoch):
    return Fit(d.utc.values,'X05',d.ra.values,d.dec.values,.16,epoch=epoch,limits=(61000.,61600.)).solve(st)


def evaluate(a,st,epoch):
    g=fit(a,st,epoch)
    news=a.copy()
    news['residual']=norm(g.res)
    for day,z in news.groupby(news.utc.astype(int)):
        x=news.drop(z.index)
        try:
            m=fit(x,g.state,epoch)
            p,c,_=m.predict(z.utc.values,'X05')
            news.loc[z.index,'hold']=AS*norm(vec(*p.T)-vec(z.ra,z.dec))
            news.loc[z.index,'sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        except (ValueError,np.linalg.LinAlgError):news.loc[z.index,'hold']=np.inf
    return g,news


def survey(i):
    w=stream/f'{i:03d}'
    z=pd.read_csv(w/'op-links.csv',dtype={'extra':str,'ids':str})
    d=raw(i)
    cache=geometry(d)
    a,b=[],[]
    cat=Catalog()
    for case,(row,ids) in enumerate(merge(z)):
        x=d[d.measurement_id.astype(str).isin(ids)].sort_values('utc').copy()
        assert len(x)==len(ids)
        st=np.array([getattr(row,k) for k in cols])
        try:
            g,y=evaluate(x,st,row.epoch)
        except (ValueError,np.linalg.LinAlgError):continue
        e=elements(g.state)
        p=pd.Series(dict(epoch=g.epoch,V=x.V.median(),n=len(x),ids=' '.join(x.measurement_id.astype(str)),**dict(zip(cols,g.state))))
        flags,detail=analyze(d,p,cache)
        # Check at both ends. An uncertain prior orbit can drift appreciably.
        r,s=y.iloc[0],y.iloc[-1]
        n1,e1=cat.near(r.utc,'X05',r.ra,r.dec,1)[0]
        n2,e2=cat.near(s.utc,'X05',s.ra,s.dec,1)[0]
        h=x.V.median()-10*np.log10(e['r'])
        item=dict(tile=i,case=case,n=len(x),days=x.utc.astype(int).nunique(),span=np.ptp(x.utc),H=h,
            V=x.V.median(),deltaV=np.ptp(x.V),rms=g.rms,hold=y.hold.max(),near=n1,sep=e1,near2=n2,sep2=e2,
            ra=r.ra,dec=r.dec,epoch=g.epoch,ids=p.ids,**e,**dict(zip(cols,g.state)),**flags)
        a.append(item)
        b.append(y.assign(tile=i,case=case))
    print('cases',i,len(a),'seeds',len(z),flush=True)
    if a:
        r=pd.DataFrame(a)
        r.to_csv(w/'op-solutions.csv',index=False)
        pd.concat(b,ignore_index=True).to_csv(w/'op-observed.csv',index=False)
        print(r.sort_values('rms')[['case','n','days','span','r','q','H','rms','hold','near','sep','near2','sep2','fast','fixed']].head(12).round(3).to_string(index=False),flush=True)
    (w/'op-fit.json').write_text(json.dumps(dict(tile=i,hypotheses=len(a))))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    stop=time.monotonic()+p.parse_args().minutes*60
    while True:
        for q in sorted(stream.glob('*/op-done.json')):
            w=q.parent
            if (w/'op-fit.json').exists() or not (w/'op-links.csv').exists():continue
            if (ROOT/'halt').exists() or (stream/'stop').exists():raise SystemExit
            survey(int(w.name))
        if time.monotonic()>=stop:break
        time.sleep(40)
