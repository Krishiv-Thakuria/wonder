"""Profile dense-field quadruples, testing other nights in all filters."""
import argparse, ctypes as ct, hashlib, json, subprocess, time
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sky import vec,basis,unit,norm,observer,tdb,SYSTEM,AS
from survey_api import ROOT
from survey_bound import profile
from survey_match import coordinates
from survey_download import fields
from fink_orbits import project
import survey_dense as dense

COLUMNS='seed r H lo hi span rms ids extra more nights closest'.split()
INDEX=['i','j','k','l']


def build(out):
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','quartet_grid.cpp','-o',str(out)],check=True)
    f=ct.CDLL(str(out.resolve())).grid4
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p]
    f.restype=None
    return f


def grid(f,d,ids):
    t,ix=np.unique(d.mjd.to_numpy()[ids],return_inverse=True)
    ix=ix.reshape(ids.shape)
    v=vec(d.ra.to_numpy()[ids],d.dec.to_numpy()[ids])
    b=basis(unit(v.mean(axis=1)))
    off=np.einsum('ijk,ilk->ijl',observer(t,'W84')[ix],b)
    xy=np.einsum('ijk,ilk->ijl',v,b)
    time=tdb(t)[ix]
    epoch=time.mean(axis=1)
    a=np.ascontiguousarray(np.concatenate([(time-epoch[:,None])[:,:,None],xy[:,:,:2]/xy[:,:,2:],off],axis=2))
    z=np.geomspace(28,400,1400)
    vz=np.linspace(-1,1,35)[:,None]*np.sqrt(2*SYSTEM/z)
    mesh=np.column_stack([np.tile(z,35),vz.ravel()])
    out=np.full((len(ids),9),np.nan)
    f(a.ctypes.data,len(ids),mesh.ctypes.data,len(mesh),out.ctypes.data)
    state=np.einsum('ijk,ikl->ijl',out[:,:6].reshape(-1,2,3),b).reshape(-1,6)
    r=norm(state[:,:3])
    H=np.median(d.V.to_numpy()[ids]-5*np.log10(r[:,None]*norm(state[:,None,:3]-observer(t,'W84')[ix])),axis=1)
    return epoch,state,r,H,out[:,6:]


class Extra:
    def __init__(self,q):
        self.q=q
        t,ix=np.unique(q.mjd,return_inverse=True)
        self.times=t
        self.obs=observer(t,'W84')
        self.tree=cKDTree(np.column_stack([vec(q.ra,q.dec)*AS,ix*8.]))
        self.v=q.V.values
        self.ids=q.id.values
        self.t=q.mjd.values

    def check(self,st,epoch,ts,V):
        use=np.flatnonzero(abs(self.times-epoch)<150)
        use=use[np.min(abs(self.times[use,None]-ts),axis=1)>.4]
        v=project(st,epoch,self.times[use],self.obs[use])
        sep,j=self.tree.query(np.column_stack([v*AS,use*8.]),distance_upper_bound=1.6)
        hit=sep<1.6
        sep,j=sep[hit],j[hit]
        ok=abs(self.v[j]-V)<1.3
        j=j[ok]
        return len(j),' '.join(self.ids[j]),len(np.unique(self.t[j].astype(int))),min(sep[ok],default=np.nan)


def analyse(f,d,src,extra):
    s=pd.read_csv(src)
    ids=s[INDEX].to_numpy(dtype=int)
    s['span']=np.ptp(d.mjd.values[ids],axis=1)
    s['H']=np.median(d.V.values[ids],axis=1)+10*np.log10(s.g.values)
    keep=(s.rms<.42)&(s.span>8)&(s.H<6.8)
    sel=s.index[keep].to_numpy()
    out=[]
    for k in range(0,len(sel),512):
        indices=sel[k:k+512]
        t,st,r,H,g=grid(f,d,ids[indices])
        for i in np.flatnonzero(g[:,0]<=.28):
            j=indices[i]
            ts=d.mjd.values[ids[j]]
            v=np.median(d.V.values[ids[j]])
            row=[j,r[i],H[i],g[i,1],g[i,2],s.span.iloc[j],g[i,0],' '.join(d.id.values[ids[j]])]
            out.append(row+list(extra.check(st[i],t[i],ts,v)))
    return pd.DataFrame(out,columns=COLUMNS),[len(s),len(sel),len(out),sum(x[8]>0 for x in out)]


def compare(f,d,s):
    ids=s[INDEX].to_numpy(dtype=int)
    start=time.monotonic()
    t,state,r,H,g=grid(f,d,ids)
    elapsed=time.monotonic()-start
    start=time.monotonic()
    errors=[]
    for j,ix in enumerate(ids):
        p=profile(d.iloc[ix])
        if p is None:
            assert np.isnan(g[j,0])
            continue
        errors.append(np.abs(np.r_[state[j]-p['state'],r[j]-p['r'],H[j]-p['H'],
                        g[j]-[p['rms'],p['lo'],p['hi']]]))
    errors=np.array(errors)
    print('trials',len(ids),'bound',len(errors),'native seconds',round(elapsed,3),
          'reference seconds',round(time.monotonic()-start,3),'worst differences',errors.max(axis=0),flush=True)
    assert errors.max()<1.e-6


def follow(a):
    dense.tile=a.tile
    dense.dest=ROOT/('dense' if a.tile==4 else f'dense{a.tile}')
    dense.center=dict(fields())[a.tile][:2]
    base=ROOT/f'blocks{a.tile}'
    base.mkdir(exist_ok=True)
    f=build(base/'grid.so')
    q=dense.load()
    extra=Extra(q)
    end=time.monotonic()+a.minutes*60
    for band in a.bands:
        m=dense.select(q,band)
        p=coordinates(m,dense.center)
        order=np.lexsort((p[:,1],p[:,0]))
        d=m.iloc[order].reset_index(drop=True)
        h=hashlib.sha256(Path('survey_quad.cpp').read_bytes())
        h.update(np.ascontiguousarray(p[order]))
        h.update('\n'.join(d.id).encode())
        folder=base/band/(h.hexdigest()[:16]+'-'+str(a.block))
        print('scanning',band,len(d),folder.name,flush=True)
        starts=list(range(0,len(d),a.block))
        out=folder/'profiles'
        out.mkdir(exist_ok=True,parents=True)
        names=[f'block-{lo:07d}' for lo in starts]
        while True:
            for name in names:
                if (ROOT/'halt').exists():return
                src=folder/(name+'.csv')
                if not src.with_suffix('.json').exists():continue
                stats=out/(name+'.json')
                if stats.exists():continue
                started=time.monotonic()
                w,counts=analyse(f,d,src,extra)
                w.to_csv(stats.with_suffix('.csv'),index=False)
                tmp=stats.with_suffix('.tmp')
                tmp.write_text(json.dumps(counts))
                tmp.replace(stats)
                print(band,name,counts,'seconds',round(time.monotonic()-started,2),flush=True)
            ready=all((out/(name+'.json')).exists() for name in names)
            merged=dense.dest/(band+'.json')
            if ready and merged.exists() and json.loads(merged.read_text()).get('fingerprint')==h.hexdigest():break
            if time.monotonic()>=end:return
            time.sleep(15)
        allrows=[]
        total=np.zeros(4,dtype=int)
        for name in names:
            w=pd.read_csv(out/(name+'.csv'))
            w['seed']+=total[0]
            allrows.append(w)
            total+=json.loads((out/(name+'.json')).read_text())
        r=pd.concat(allrows,ignore_index=True)
        assert total[0]==json.loads(merged.read_text())['counts'][-1]
        assert len(r)==total[2]
        tmp=dense.dest/(band+'-result.tmp')
        r.to_csv(tmp,index=False)
        tmp.replace(tmp.with_suffix('.csv'))
        print('complete',band,total.tolist(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--bands',nargs='+',default=['gri','z'])
    p.add_argument('--tile',type=int,default=28)
    p.add_argument('--block',type=int,default=6000)
    p.add_argument('--minutes',type=float,default=0.)
    follow(p.parse_args())
