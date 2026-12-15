"""Refit VIDEO four-night paths, search for other dates and check controls."""
from vista_blind import *
from sky import AS,norm
from orbit import Gravity
def fit(d,r,free=False):
    u=Fit(d.mjd,site,d.ra,d.dec,.18,limits=(55000.,60000.))
    x=u.initial(r) if np.isscalar(r) else r
    if free:return u.solve(x)
    return limited(u,x)
def screen(d,h):
    results=[]
    tree=cKDTree(vec(d.ra,d.dec))
    cat=Catalog()
    for i,r in h.iterrows():
        if (home/'stop').exists() or (ROOT/'halt').exists():break
        a=d.loc[r[keys].to_numpy(int)].sort_values('mjd')
        if a.mjd.astype(int).nunique()!=4:continue
        try:
            g=fit(a,1./r.g)
            e=elements(g.state)
            if not (e['a']>0. and g.rms<.39 and e['q']>5.):continue
            t,ix=np.unique(d.mjd,return_inverse=True)
            u=abs(t-a.mjd.mean())<140
            m,s,_=g.predict(t[u],site)
            B=np.flatnonzero(u)
            more=[]
            for j,indices in enumerate(tree.query_ball_point(vec(*m.T),2./AS)):
                if len(indices):
                    more.extend(d.index[k] for k in indices if ix[k]==B[j] and int(t[B[j]]) not in a.mjd.astype(int).values)
            name,sep=cat.near(a.mjd.iloc[0],site,a.ra.iloc[0],a.dec.iloc[0],1)[0]
            row=dict(trial=i,ids=' '.join(a.id),days=np.ptp(a.mjd),rms=g.rms,r=e['r'],q=e['q'],inc=e['inc'],
                     m=a.V.median(),span=np.ptp(a.V),near=name,sep=sep,extra=' '.join(d.loc[more].id),n=len(more),epoch=g.epoch,**dict(zip(cols,g.state)))
            results.append(row)
            if len(more) or sep<30:print('hit',i,name,sep,round(g.rms,4),r[keys].to_list(),more,flush=True)
        except (ValueError,RuntimeError,np.linalg.LinAlgError):continue
    return pd.DataFrame(results)
def run(key,n):
    w=home/(key+'-'+str(n))
    a=available()
    a=a[a.target.str.startswith('201') if key=='XMM' else a.target.str.startswith('031')]
    check=pd.read_csv(w/'measurements.csv').set_index('idx')
    assert len(a)==n and set(check.row)<=set(a.row)
    print('distinct input rows',len(a),flush=True)
    b=select(data(a))
    center=(35.55,-4.8) if key=='XMM' else (53.,-27.9)
    p=coords(b,center,station=site)
    d=b.iloc[np.lexsort((p[:,1],p[:,0]))].reset_index(drop=True)
    assert np.array_equal(d.loc[check.index].id,check.id)
    h=pd.read_csv(w/'quad.csv')
    print('quadruples',len(h))
    r=screen(d,h)
    if not len(r):print('none passed');return
    r.to_csv(w/'fitted.csv',index=False)
    d[d.id.isin(' '.join(r.extra).split())].to_csv(w/'further.csv',index=False)
    print('passed',len(r),'extra',sum(r.n>0),'known',sum(r.sep<20))
    print(r.nsmallest(6,'rms').iloc[:,:13].round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('key')
    p.add_argument('n',type=int)
    x=p.parse_args()
    run(x.key,x.n)
