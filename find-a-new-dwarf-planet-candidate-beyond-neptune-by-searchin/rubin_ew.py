"""Test the possible recovery of 2026 EW138 in a second apparition."""
from rubin_followdec import *
from rubin_opjoin import to_obs,solve,offset,state,archive

def prior(live):
    tag='2026 EW138'
    if live:
        cat=Catalog()
        j=np.flatnonzero(cat.name==tag).item()
        a=archive(tag)
        assert (a['code']==b'X05').all()
        pd.DataFrame([dict(name=tag,epoch=cat.t[j],**dict(zip(cols,state(cat,j))))]).to_csv(saved/'EW138-start.csv',index=False)
        pd.DataFrame(dict(utc=a['mjd'],ra=a['ra'],dec=a['dec'])).to_csv(saved/'EW138-prior.csv',index=False)
    m=to_obs(pd.read_csv(saved/'EW138-prior.csv'))
    b=pd.read_csv(saved/'EW138-start.csv').iloc[0]
    f=solve(m,b[cols].values.astype(float),b.epoch)
    return m,f

def test(live):
    m,f=prior(live)
    print('prior',len(m),f.rms,np.ptp(m['mjd']),flush=True)
    if live:
        d=get_full(3)
        x=d[d.oid.isin([171303966800871502,171312759402659907])]
        a=x[x.utc.astype(int)==61380].sort_values('utc')
        init=a.iloc[:1]
        print('initial miss',offset(f,init).err.iloc[0],flush=True)
        g=solve(np.r_[m,to_obs(init)],f.state,f.epoch)
        z=offset(g,d)
        print('extended',len(z),'RMS',g.rms,'within 1',sum(z.err<1))
        print(z.sort_values('err').groupby(z.utc.astype(int)).head(1)[['oid','utc','V','sigma','err']].round(4).to_string(index=False),flush=True)
        q=z[z.err<1.].sort_values('utc')
        q.to_csv(saved/'EW138-observed.csv',index=False)
    q=pd.read_csv(saved/'EW138-observed.csv')
    assert q.visit.nunique()==len(q)
    print('selected',len(q),'nights',q.utc.astype(int).value_counts().to_dict(),flush=True)
    init=q[q.utc.astype(int)==61380].iloc[:1]
    g=solve(np.r_[m,to_obs(init)],f.state,f.epoch)
    z=offset(g,q[q.utc.astype(int)!=61380])
    print('predict other nights',len(z),'rms',np.mean(z.err**2)**.5,'max',z.err.max())
    y=np.r_[m,to_obs(q)]
    u=solve(y,g.state,g.epoch)
    print('joint',len(y),np.ptp(y['mjd']),'rms',u.rms,'max',norm(u.res).max(),'r',elements(u.state)['r'])
    for day,v in q.groupby(q.utc.astype(int)):
        h=solve(np.r_[m,to_obs(q.drop(v.index))],u.state,u.epoch)
        w=offset(h,v)
        print('omit',day,len(v),'max',w.err.max(),'rms',np.mean(w.err**2)**.5,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    test(p.parse_args().freeze)
