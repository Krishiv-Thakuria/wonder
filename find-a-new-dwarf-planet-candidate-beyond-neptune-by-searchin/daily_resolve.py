"""Recheck candidate paths and earlier anonymous positions at new catalog orbits."""
from daily_designations import *
from sky import rows,dtype
from orbit import Gravity
from known import intersections
from sky import basis,earth,C,unit
from scipy.interpolate import CubicSpline
dest=Path('measurements')
def inputs():
    out=[]
    for name in ['xmm-positions','july-full','dec-motion-object','virgo-obs']:
        d=pd.read_csv(dest/f'{name}.csv')
        d['label']=name
        if name=='xmm-positions':d['label']+='-'+d.key.astype(str)
        out.append(d[['label','utc','ra','dec','measurement_id']])
    return pd.concat(out,ignore_index=True)
def prior(x,epoch,source):
    # Seven-day discovery arcs are unsuitable for sweeping decades blindly.
    # Find sufficiently close sky positions in the year of the observations.
    t=np.arange(60900.,61410.)
    model=Gravity(60890.,61416.)
    at=model.integrate(x,epoch,t.min()-4,t.max()+3)
    y=at(t)[:,:3]-earth(t)
    for _ in range(3):y=at(t-norm(y)/C)[:,:3]-earth(t)
    pos=CubicSpline(t,unit(y))
    a=source[(source['mjd']>=t[0])&(source['mjd']<t[-1])]
    dist=AS*norm(pos(a['mjd'])-vec(a['ra'],a['dec']))
    p=a[dist<120.]
    if not len(p):return pd.DataFrame()
    b=pd.DataFrame(p)
    for k in ['code','name','band']:b[k]=b[k].str.decode('ascii').str.strip()
    obs=Fit(b.mjd,b.code,b.ra,b.dec,.25,epoch=epoch)
    b['miss']=AS*norm(obs.evaluate(x,obs.t,obs.obs)[0]-obs.v)
    return b[b.miss<3.].copy()
def fresh():
    cat,ix=changes()
    b=inputs()
    a=rows()
    source=a[a['mjd']>60900]
    captures=[]
    states=[]
    for k in ix:
        name=cat.name[k]
        f=Fit(b.utc,'X05',b.ra,b.dec,.17,epoch=cat.t[k])
        x=state(cat,k)
        ds=AS*norm(f.evaluate(x,f.t,f.obs)[0]-f.v)
        b[name]=ds
        states.append(dict(label=name,epoch=cat.t[k],**dict(zip(cols,x))))
        p=prior(x,cat.t[k],source)
        if len(p):
            print(name,'ITF',len(p),p.name.value_counts().to_dict(),'max',p.miss.max(),flush=True)
            captures.append(p.assign(label=name))
    print('minimum separation in each group',b.groupby('label')[cat.name[ix].tolist()].min().min(axis=1))
    pd.concat(captures,ignore_index=True).to_csv(root/'anonymous.csv',index=False)
    pd.DataFrame(states).to_csv(root/'states.csv',index=False)
    b.to_csv(root/'remaining.csv',index=False)
if __name__=='__main__':fresh()
