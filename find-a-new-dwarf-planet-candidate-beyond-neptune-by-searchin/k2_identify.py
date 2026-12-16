"""Propagate nominal MPC and SBDB states to Kepler for the 2016 search."""
from k2_486 import *
from orbit import Gravity
from known import Catalog
from sky import AU,kernel,DAY0
from decam_g5jpl import download,position
import gzip

def mpc_states():
    cat=Catalog()
    m=(cat.M+np.pi)%(2*np.pi)-np.pi
    e=cat.e
    E=m+.85*e*np.sign(m)
    for k in range(40):
        E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-m))<1.e-9
    c=np.cos(E)[:,None];s=np.sin(E)[:,None]
    y=cat.q*np.sqrt(1-e[:,None]**2)
    pos=cat.S+(cat.p*(c-e[:,None])+y*s)*cat.a[:,None]
    vel=cat.V+(-cat.p*s+y*c)*(np.sqrt(MU/cat.a)/(1-e*np.cos(E)))[:,None]
    z=pd.DataFrame(np.c_[pos,vel],columns=cols)
    z['designation']=cat.name;z['epoch']=cat.t
    z['catalog']='MPC'
    return z
def states():
    j=download()
    print('SBDB missing mean anomaly',j.loc[j.ma.isna(),'pdes'].tolist(),flush=True)
    j=j.dropna(subset=['ma']).reset_index(drop=True)
    s,t=position(j)
    a=pd.DataFrame(s,columns=cols)
    a['epoch']=t;a['designation']=j.pdes.astype(str);a['catalog']='SBDB'
    b=mpc_states()
    return pd.concat([a,b],ignore_index=True)
def epochs():
    t=pd.read_csv(tag/'times.csv').tdb.to_numpy()
    return t[[0,16,-1]]
def sky_at(g,t,obs,s,e):
    fun=g.integrate(s,e,t.min()-28.,t.max()+.1)
    dt=t.copy()
    for _ in range(5):
        r=fun(dt)[:,:3]-obs
        dt=t-norm(r)/C
    if dt.min()<t.min()-28.:raise ValueError('excessive distance')
    return unit(r)
def check(z,verbose=False):
    s=z[cols].to_numpy(float)
    tt=z.epoch.to_numpy(float)
    t=epochs()
    pred=positions(pd.read_csv(lead/'paths.csv'),spline(),t)[3]
    obs=spline()(t)
    g=Gravity(min(t.min()-40.,tt.min()),max(t.max(),tt.max()))
    rows=[]
    for j in range(len(s)):
        if j%32==0 and stop():raise SystemExit
        try:
            if str(z.iloc[j].designation) in ('134340','(134340) Pluto'):
                # The force model already contains the Pluto system. Avoid
                # accelerating its catalog row under its own point mass.
                tau=t.copy()
                for _ in range(5):
                    r=planet(tau,9)-obs
                    tau=t-norm(r)/C
                v=unit(r)
            else:v=sky_at(g,t,obs,s[j],tt[j])
            sep=AS*norm(pred-v)
            a,d=lonlat(v[1])
            rows.append((a,d,*sep))
        except (ArithmeticError,ValueError):
            rows.append((np.nan,)*5)
        if verbose and j%500==0:print('propagated',j,'of',len(s),time.ctime(),flush=True)
    return pd.concat([z.reset_index(drop=True),pd.DataFrame(rows,columns=['ra','dec','first','middle','last'])],axis=1)
def run():
    out=base/'identifications'
    out.mkdir(exist_ok=True)
    a=states()
    print('input',a.groupby('catalog').size().to_dict(),a.epoch.min(),a.epoch.max(),flush=True)
    done=[]
    for i in range(0,len(a),250):
        if stop():return
        path=out/f'part-{i}.csv.gz'
        sub=a.iloc[i:i+250]
        if not path.exists():check(sub).to_csv(path,index=False)
        y=pd.read_csv(path,dtype={'designation':str})
        assert np.allclose(y[cols],sub[cols],atol=1.e-11)
        redo=y.designation.isin(['134340','(134340) Pluto'])
        if redo.any():
            y.loc[redo]=check(y.loc[redo,cols+['epoch','designation','catalog']]).to_numpy()
        print(i+len(y),'minimum',y.middle.min().round(2),'failed',y.middle.isna().sum(),time.ctime(),flush=True)
        done.append(y)
    x=pd.concat(done,ignore_index=True)
    x.to_csv(out/'comparison.csv.gz',index=False)
    for key,y in x.groupby('catalog'):
        print(key,y.nsmallest(5,'middle')[['designation','ra','dec','first','middle','last']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
