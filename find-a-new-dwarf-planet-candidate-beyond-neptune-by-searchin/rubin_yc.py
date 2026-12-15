"""Check a blind high-cadence detection of 2025 YC23 against earlier records."""
import gzip,lzma
from pathlib import Path
from rubin_dh64 import saved,area,archive,solve,Catalog,cols,pd,np,sources,at,to_obs,AS,norm,vec,elements,argparse
from proximity import state
from sky import dtype
from rubin_return import query_epoch
name='2025 YC23'
def freeze():
    a=archive(name)
    ar=pd.DataFrame({k:a[k] for k in ('mjd','ra','dec')})
    ar['code']=np.char.decode(a['code'])
    ar.to_csv(saved/'yc23-archive.csv',index=False)
    cat=Catalog()
    j=np.flatnonzero(cat.name==name).item()
    pd.DataFrame([dict(name=name,epoch=cat.t[j],**dict(zip(cols,state(cat,j))))]).to_csv(saved/'yc23-initial.csv',index=False)
    w=area/'optimized1'
    states=pd.read_csv(w/'1-fits.csv')
    best=states.sort_values(['nights','n','rms'],ascending=[False,False,True]).iloc[0]
    print('selected',int(best['case']),best.nights,best.n,'of',len(states),flush=True)
    best.to_frame().T.to_csv(saved/'yc23-blind-state.csv',index=False)
    which=str(int(best['case'])).encode()
    rows=[]
    key=w/'1-used.csv.xz'
    with (lzma.open(key,'rb') if key.exists() else gzip.open(w/'1-used.csv.gz','rb')) as f:
        header=f.readline()
        for line in f:
            if line.rsplit(b',',2)[1]==which:
                rows.append(line)
                if len(rows)==best.n:break
    assert len(rows)==best.n
    (saved/'yc23-blind.csv').write_bytes(header+b''.join(rows))

def read():
    b=pd.read_csv(saved/'yc23-blind.csv')
    s=pd.read_csv(saved/'yc23-blind-state.csv').iloc[0]
    t=pd.read_csv(saved/'yc23-initial.csv').iloc[0]
    ar=pd.read_csv(saved/'yc23-archive.csv')
    a=np.zeros(len(ar),dtype=dtype)
    for k in ['mjd','ra','dec','code']:a[k]=ar[k].values
    return a,b,s,t

def tests():
    a,b,s,t=read()
    assert b.visit.is_unique and b.measurement_id.is_unique
    f=solve(to_obs(b),s[cols].to_numpy(float),s.epoch)
    y=a[a['code']==b'T09']
    x=a[a['code']==b'X05']
    print('blind',len(b),'dates',b.utc.astype(int).nunique(),'span',np.ptp(b.utc),'rms',f.rms,flush=True)
    for z in (x,y):
        co,c,_=f.predict(z['mjd'],z['code'])
        err=AS*norm(vec(*co.T)-vec(z['ra'],z['dec']))
        print(z['code'][0],len(z),'max error',np.max(err),'predicted major',np.sqrt(np.linalg.eigvalsh(c)[:,1]).max(),flush=True)
    g=solve(a,t[cols].to_numpy(float),t.epoch)
    print('old fit',len(a),g.rms,'r',elements(g.state)['r'],flush=True)
    return a,b,f,g

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    tests()
