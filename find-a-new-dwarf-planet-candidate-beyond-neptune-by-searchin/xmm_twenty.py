"""Test long links supported by sparse endpoints against fixed sources and held-out visits."""
from xmm_candidates import *
from stripe_deep import analyze
from types import SimpleNamespace

def fitboth(d,r,b,w=.30):
    g=force(d,r)
    y=pd.concat([d[['utc','ra','dec']].assign(code='X05'),b[['mjd','ra','dec','code']].rename(columns={'mjd':'utc'})])
    sig=np.r_[np.repeat(.15,len(d)),np.repeat(w,len(b))]
    return Fit(y.utc,y.code,y.ra,y.dec,sig,epoch=g.epoch).solve(g.state)

def examine(d,r,b):
    g=fitboth(d,r,b)
    print('joint',len(d),len(b),np.ptp(np.r_[d.utc,b.mjd]),g.rms,elements(g.state),flush=True)
    print('offsets',g.res[-len(b):].round(3),flush=True)
    for j in (0,-1):
        a=fitboth(d,r,b.iloc[[j]])
        pred,_,_=a.predict(b.mjd.to_numpy(),b.code.to_numpy())
        print('one endpoint',j,'hold',AS*norm(vec(*pred.T)-vec(b.ra,b.dec)),flush=True)
    for day in sorted(d.utc.astype(int).unique()):
        mask=d.utc.astype(int)==day
        try:
            a=fitboth(d[~mask],r,b)
            y=at(a,d[mask])
            print('hold day',day,round(y.dist.max(),3),round(y.sigma.max(),3),round(elements(a.state)['a'],2),flush=True)
        except (ValueError,np.linalg.LinAlgError) as e:print('unstable',day,flush=True)
    return g

def test(tag0='000-0-3',name='s14c7e'):
    d,r=next((d,r) for lab,r,d in unpack(final=1) if tag(lab,r)==tag0)
    a=pd.read_csv(output/f'prior-{tag0}.csv')
    b=a[a.name==name].sort_values('mjd').reset_index(drop=True)
    g=examine(d,r,b)
    s=analyze(SimpleNamespace(id='xls-'+name,ra=b.ra.mean(),dec=b.dec.mean()))
    print(s.round(3).to_string(index=False),flush=True)
    if len(s):s.to_csv(output/f'{name}-deep.csv',index=False)
if __name__=='__main__':test()
