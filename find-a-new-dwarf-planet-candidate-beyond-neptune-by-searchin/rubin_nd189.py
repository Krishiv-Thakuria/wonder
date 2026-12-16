"""Two Rubin visits from the velocity search. Check for uncatalogued observations of 2025 ND189."""
from rubin_decaprior import *
from rubin_within_prior import original
from rubin_decadrift import read
from rubin_dig import requests_for,extract,bands,nsc,write
from pathlib import Path
p=out/'nd189'
name='2025 ND189'

def configure(label):
    global p,name,clusters,runlabel
    name=label
    clusters,runlabel={'2025 ND189':([1033,1220],'first'),'2025 KJ59':([1180,1519],'long')}[name]
    p=out/name.split()[-1].lower()

configure(name)

def fit(x,r):
    f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,x.sig,epoch=r.epoch,limits=(55000.,62500.))
    return f.solve(r[statecols].to_numpy(float))
def test(f,x,code='X05'):
    u,c,_=f.predict(x.mjd,code)
    return AS*norm(vec(x.ra,x.dec)-vec(*u.T)),np.sqrt(np.linalg.eigvalsh(c)[:,1])

def start():
    p.mkdir(exist_ok=True)
    a=original(name).assign(sig=.16)
    cat=Catalog()
    j=np.flatnonzero(cat.name==name).item()
    s=pd.Series(dict(epoch=cat.t[j],**dict(zip(statecols,state(cat,j)))))
    b=pd.read_csv(out/runlabel/'rubin.csv.gz')
    y=pd.read_csv(out/runlabel/'alerts.csv.gz')
    c=y[y.group.isin(b[b.cluster.isin(clusters)].index)].copy()
    assert len(c)>=4 and len(a)>=9
    a.to_csv(p/'known.csv',index=False)
    s.to_frame().T.to_csv(p/'state.csv',index=False)
    c.to_csv(p/'six.csv',index=False)
    f=fit(a,s)
    for key,z in c.groupby('group'):
        b=c[c.group!=key]
        h=fit(pd.concat([a,b]),s)
        print('withheld',key,len(z),'errors',test(h,z)[0],flush=True)
    joint=fit(pd.concat([a,c]),s)
    print('joint',joint.rms,test(joint,c)[0],flush=True)
    return a,s,c,joint

def extend():
    a,s,c,f=start()
    d=read()
    d=d[(abs(d.ra-c.ra.mean())<6.)&(abs(d.dec-c.dec.mean())<5.)].copy()
    d['mjd']=d.utc
    d['code']='X05'
    t,k=np.unique(d.utc.to_numpy(),return_inverse=True)
    coord,cov,_=f.predict(t,'X05')
    d['gap']=AS*norm(vec(*coord.T)[k]-vec(d.ra,d.dec))
    d['formal']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])[k]
    d=d[d.gap<6.].copy()
    d['seed']=d.measurement_id.isin(c.measurement_id)
    d['published']=abs(d.mjd.to_numpy()[:,None]-a.mjd.to_numpy()).min(axis=1)<.00005
    d.to_csv(p/'close.csv',index=False)
    print('other alerts within 6 arcsec',sum(~(d.seed|d.published)),flush=True)
    print(d[~d.seed][['measurement_id','mjd','band','V','gap','formal','snr','published']].round(4).head(16).to_string(index=False),flush=True)
    ok=d[(d.gap<.6)&(abs(d.V-c.V.median())<1.3)&~d.published]
    assert ok.measurement_id.is_unique and ok.mjd.is_unique and ok.seed.sum()==len(c)
    ok=ok.assign(measurement_id=ok.measurement_id.astype('string'))
    x=pd.concat([a,ok],ignore_index=True)
    x.to_csv(p/'all.csv',index=False)
    f=fit(x,s)
    print('joint',len(x),f.rms,elements(f.state),flush=True)
    return f,ok.V.median()
def locate(f,V):
    x=all_visits()
    x=x[AS*norm(vec(x.ra,x.dec)-f.v[0])<30*3600].copy()
    x['mid']=x.mjd+x.exptime/172800.
    u,c,_=f.predict(x.mid,'W84')
    x['lon'],x['lat']=u.T
    x['dist']=AS*norm(vec(x.ra,x.dec)-vec(*u.T))/3600
    x['sig'],x['minor']=np.sqrt(np.linalg.eigvalsh(c))[:,::-1].T
    x['c00'],x['c01'],x['c11']=c[:,0,0],c[:,0,1],c[:,1,1]
    x['margin']=x.depth95+x['filter'].map(bands)-V
    x['V']=V
    x['name']=name
    x=x[x.dist<1.22]
    x.to_csv(p/'visits.csv',index=False)
    print('coverage',len(x),'dates',x.mid.astype(int).nunique(),'useful',len(list(requests_for(x))),'best depth',x.margin.max(),'sigma',x.sig.min(),flush=True)
    return x
def earlier(x):
    parts=[]
    for j,(sql,q) in enumerate(requests_for(x)):
        if stop():break
        h=hashlib.sha256(sql.encode()).hexdigest()[:16]
        path=p/(h+'.csv.gz')
        fresh=not path.exists()
        if fresh:
            b=nsc(sql,timeout=160)
            if not b.startswith(b'mjd,ra,dec') or b.count(b'\n')>=30000:raise ValueError(b[:100])
            write(path,b)
        z=extract(q,pd.read_csv(path))
        if len(z):
            parts.append(z)
            v=pd.concat(parts,ignore_index=True)
            v.to_csv(p/'deep.csv.gz',index=False)
            print(j,len(z),'best',v[v['diff'].abs()<1.15].distance.min(),flush=True)
        if fresh:time.sleep(125)
if __name__=='__main__':
    if len(sys.argv)>1:configure(sys.argv[1])
    earlier(locate(*extend()))
