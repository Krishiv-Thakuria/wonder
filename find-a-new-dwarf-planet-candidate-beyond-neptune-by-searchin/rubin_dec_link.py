"""Independent search of the latest Rubin alerts in wide cones."""
from rubin_dec_sky import *
from ztf_tracks import coords,keys
from ztf_sparse import fitall
from ztf_extra import cols
from sky import SYSTEM,AS,norm,vec,elements
from arc_nodes import limited
from orbit import Fit
from known import Catalog
from rubin_dk64 import at
import ctypes as ct,subprocess

def build(pair,wide=wide):
    wide.mkdir(exist_ok=True,parents=True)
    lib=wide/f'quad{int(pair)}.so'
    args=['c++','-std=c++17','-shared','-O3','-fPIC','survey_quad.cpp','-o',str(lib)]
    if pair:args+=['-DWITH_PAIR']
    subprocess.run(args,check=True)
    f=ct.CDLL(str(lib.resolve())).quad
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f

def screen(fn,center,x,root):
    p=coords(x.assign(mjd=x.utc),center,station='X05')
    ind=np.lexsort((p[:,1],p[:,0]))
    p=np.ascontiguousarray(p[ind],dtype='f8')
    y=x.iloc[ind].reset_index(drop=True)
    file=root/'trial.part'
    n=np.zeros(5,dtype='i8')
    code=fn(p.ctypes.data,len(x),str(file).encode(),n.ctypes.data,52.)
    if code:
        file.unlink(missing_ok=True)
        raise RuntimeError((code,n))
    q=pd.read_csv(file)
    file.unlink()
    print('search',root.name,len(x),'counts',n,flush=True)
    return n,y,q

def solve(v,g0):
    f=Fit(v.utc,'X05',v.ra,v.dec,.16,limits=(61330.,61400.))
    return limited(f,f.initial(g0),.0011)

def search(k,fn,pair,wide=wide,points=fields,reader=getone):
    label=f'{k:03d}-{int(pair)}'
    folder=wide/label
    folder.mkdir(exist_ok=True)
    raw=reader(k)
    if len(raw)<4:return
    x=prepare(raw)
    if not 4<=len(x)<=24000:return
    center=list(points())[k][:2]
    count,d,q=screen(fn,center,x,folder)
    if not len(q):return dict(count=count.tolist(),n=len(x),kept=0)
    cat=Catalog()
    accepted=[]
    outcomes=[]
    obs=[]
    print('tested',len(q),flush=True)
    seen=set()
    for row in q.sort_values('rms').itertuples():
        if (ROOT/'halt').exists() or (wide/'stop').exists():return
        ids=tuple([row.i,row.j,row.k,row.l])
        if any(set(ids)<=s for s in accepted):continue
        if row.rms>.40:continue
        z=d.iloc[list(ids)]
        try:
            g=solve(z,1./row.g)
            el=elements(g.state)
            if g.rms>.22 or el['a']<0 or el['q']<5. or el['r']<29.:continue
            pred=at(g,raw)
            sel=pred[(pred.dist<.62)&(abs(pred.V-z.V.median())<1.15)].sort_values('dist').drop_duplicates('visit').sort_values('utc')
            if len(sel)<4:continue
            key=tuple(sorted(sel.measurement_id))
            if key in seen:continue
            seen.add(key)
            h=solve(sel,el['r'])
            ee=elements(h.state)
            if ee['q']<5. or ee['a']<0 or h.rms>.22 or ee['r']<29.:continue
        except (ValueError,np.linalg.LinAlgError):continue
        ref=sel.iloc[len(sel)//2]
        name,sep=cat.near(ref.utc,'X05',ref.ra,ref.dec,1)[0]
        accepted.append(set(d.index[d.measurement_id.isin(sel.measurement_id)]))
        j=len(outcomes)
        y=sel.assign(seed=sel.measurement_id.isin(z.measurement_id),tile=k,case=j,residual=norm(h.res))
        obs.append(y)
        out=dict(tile=k,case=j,n=len(y),days=y.utc.astype(int).nunique(),V=y.V.median(),H=y.V.median()-10*np.log10(ee['r']),
             epoch=h.epoch,rms=h.rms,near=name,gap=sep,**ee,**dict(zip(cols,h.state)))
        outcomes.append(out)
        print('accepted',label,j,len(y),out['days'],round(ee['r'],2),round(out['H'],2),name,sep,flush=True)
    if outcomes:
        pd.DataFrame(outcomes).to_csv(folder/'fits.csv',index=False)
        pd.concat(obs,ignore_index=True).to_csv(folder/'visits.csv.gz',index=False)
    return dict(count=count.tolist(),n=len(x),kept=len(outcomes))

def run(minutes,wide=wide,points=fields,reader=getone):
    end=time.monotonic()+minutes*60
    libs=[build(False,wide),build(True,wide)]
    while True:
        for f in sorted(wide.glob('*.json')):
            k=int(f.stem)
            for pair,fn in enumerate(libs):
                if (ROOT/'halt').exists() or (wide/'stop').exists():return
                out=wide/f'{k:03d}-{pair}.done'
                if out.exists():continue
                z=search(k,fn,pair,wide,points,reader)
                if (ROOT/'halt').exists() or (wide/'stop').exists():return
                out.write_text(json.dumps(z))
        if time.monotonic()>=end:return
        time.sleep(40)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    run(p.parse_args().minutes)
