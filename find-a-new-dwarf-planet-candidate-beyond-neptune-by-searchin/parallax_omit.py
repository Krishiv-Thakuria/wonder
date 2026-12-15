"""Audit every new orbit against its constituent ZTF alerts and omitted visits."""
from parallax_four import *
def omit(d,r,station='I41',sig=.205,key='oid'):
    def model(x):
        st=x.code if station is None else station
        return Fit(x.mjd,st,x.ra,x.dec,sig,epoch=r.epoch,limits=(49000.,61600.)).solve(r[cols].to_numpy(float))
    g=model(d)
    a=elements(g.state)
    result=[]
    for uid,x in d.groupby(key):
        train=d[d[key]!=uid]
        m=model(train)
        site=x.code if station is None else station
        rd,c,_=m.predict(x.mjd.to_numpy(),site)
        err=AS*norm(vec(*rd.T)-vec(x.ra,x.dec))
        sigma=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        p=g.predict(x.mjd.to_numpy(),site)[0]
        y=vec(*p.T)
        v=vec(x.ra,x.dec)
        B=basis(y[0])[:2].T
        obs=AS*(v[-1]-v[0])@B
        pred=AS*(y[-1]-y[0])@B
        result.append(dict(uid=uid,mjd=x.mjd.min(),n=len(x),V=x.V.median(),scatter=np.ptp(x.V),
                magerr=x.sigmapsf.median() if 'sigmapsf' in x else np.nan,minutes=np.ptp(x.mjd)*1440.,
                observed=norm(obs),predicted=norm(pred),change=norm(obs-pred),dot=obs@pred,
                miss=err.max(),sigma=sigma.max(),radius=elements(m.state)['r']))
    return pd.DataFrame(result),g
def test(i):
    w=folder/f'{i:03d}'
    records=pd.read_csv(w/'fitted.csv')
    d=pd.read_csv(w/'members.csv')
    for _,r in records.iterrows():
        if r.sep<10:continue
        b=d[d.oid.isin(r.ids.split())].drop_duplicates('candid').sort_values('mjd')
        res,g=omit(b,r)
        print(i,r.trial,round(g.rms,3),round(r.r,2),'dV',np.ptp(b.V),flush=True)
        print(res.round(3).to_string(index=False),flush=True)
        res.to_csv(w/f'omit-{r.trial}.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tiles',nargs='+',type=int)
    for i in p.parse_args().tiles:test(i)
