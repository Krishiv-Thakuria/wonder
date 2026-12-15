"""Predict possible infrared recoveries for known and candidate orbits."""
from vista_lists import *
from known import Catalog,tdb,observer,Gravity
from proximity import state
from sky import DATA,C,unit
from scipy.spatial import cKDTree
import argparse
def screen(a,cat,dist=.84):
    out=[]
    for k,idx in a.groupby(a.day//3).indices.items():
        if (ROOT/'halt').exists() or (home/'stop').exists():break
        day=k*3+1.5
        u=cat.approx(float(tdb(day)),observer(np.array([day]),site)[0])
        z=a.iloc[idx]
        rows=cKDTree(u).query_ball_point(vec(z.s_ra,z.s_dec),(dist+.22)*3600/AS)
        out.extend((int(idx[j]),i) for j,ids in enumerate(rows) for i in ids)
    return pd.DataFrame(out,columns=['row','index'])
def evaluate(t,state0,epoch):
    utc=np.array(t)
    tend=tdb(utc)
    obs=observer(utc,site)
    model=Gravity(min(tend.min(),epoch)-6,max(tend.max(),epoch)+4)
    at=model.integrate(state0,epoch,tend.min()-6,tend.max()+2)
    y=at(tend)[:,:3]-obs
    for _ in range(3):y=at(tend-norm(y)/C)[:,:3]-obs
    r=norm(y+obs)
    return unit(y),5*np.log10(r*norm(y))
def find(d,cat,ix):
    data=(DATA/'Distant.txt').read_text().splitlines()
    h=pd.to_numeric(pd.Series([s[8:13] for s in data if len(s)>=103]),errors='coerce').values
    assert len(h)==len(cat.name)
    parts=[]
    for k,z in ix.groupby('index'):
        b=d.iloc[z.row].copy()
        if len(b)<3:continue
        x,mu=evaluate(b.mjd,state(cat,k),cat.t[k])
        b['row']=b.index
        b['name']=cat.name[k]
        b['ra'],b['dec']=lonlat(x)
        b['H']=h[k]
        b['V']=h[k]+mu
        b['sep']=AS*norm(x-vec(b.s_ra,b.s_dec))/3600.
        parts.append(b[b.sep<b.s_fov/2+.06])
    return pd.concat(parts)
def main(name):
    home.mkdir(parents=True,exist_ok=True)
    cat=Catalog()
    d=lists(name)
    a=screen(d,cat)
    print('rows',len(d),'rough',len(a),'orbits',a['index'].nunique(),flush=True)
    b=find(d,cat,a)
    b.to_csv(home/(name+'-known.csv'),index=False)
    z=b[(b.minutes<18)&(b['V']<24.7)]
    print(z.groupby('name').agg(N=('day','size'),dates=('day','nunique'),V=('V','median'),H=('H','median'),minimum=('sep','min')).sort_values('V').round(3).head(20))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',nargs='?',default='VIDEO')
    main(p.parse_args().name)
