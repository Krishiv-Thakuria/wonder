"""Freeze the eight highest scoring C9 paths before inspecting other cadences."""
from k2_validation import *
cols=['x','y','z','vx','vy','vz']
def models():
    paths=[packet/f'{k}.npz' for k in pd.read_csv(packet/'manifest.csv')['index']]
    d=pd.read_csv(packet/'kepler.csv')
    curve=CubicSpline(d.tdb.to_numpy(),d[['x','y','z']].to_numpy(),extrapolate=False)
    f=Field(rect=patch,paths=paths,curve=curve)
    a=pd.read_csv(packet/'peaks.csv')
    a=a[a.label=='science'].copy()
    assert len(a)==8
    xy=a[['x','y']].to_numpy()
    motion,s=f.tracks(xy,*a[['rho','prograde','normal']].to_numpy().T)
    z=pd.DataFrame(s,columns=cols)
    z['epoch']=f.epoch-a.rho.to_numpy()/C
    z['ra'],z['dec']=f.ref.all_pix2world(xy+[f.x,f.y],0).T
    z['trial']=np.arange(1,len(a)+1)
    z['discovery_score']=a.score.to_numpy()
    return z,curve

def positions(z,curve,t):
    lag=t[None,:]-z.epoch.to_numpy()[:,None]
    return predict(z[cols].to_numpy(),lag,curve(t))[0]

def plan():
    z,curve=models()
    print(z[['trial','ra','dec','discovery_score']].round(6).to_string(index=False))
    z.to_csv(packet/'hypotheses.csv',index=False)
    t=np.arange(57563.5,57570.,.05)
    sky=positions(z,curve,t)
    rows=[]
    for k,u in enumerate(sky):
        a,b=lonlat(u)
        rows.append(pd.DataFrame(dict(tdb=t,trial=k+1,ra=a,dec=b)))
    pd.concat(rows).to_csv(packet/'predicted.csv',index=False)
    pd.DataFrame(dict(index=keys()[32:43])).to_csv(packet/'holdout.csv',index=False)
if __name__=='__main__':plan()
