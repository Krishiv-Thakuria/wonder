"""Blind VST search across single-filter visits using the station X11 observer."""
from vst_measure import *
from rubin_oplinks import fourth
from ztf_extra import cols
from pixels import project
from sky import basis,AS,vec,norm,dtype,elements
from anchors import Arc
from orbit import Fit
import subprocess,ctypes as ct,json


def library():
    so=base/'atlas.so'
    subprocess.run(['c++','-O3','-DVST_WINDOW','-std=c++17','-shared','-fPIC','fink_triplets.cpp','-o',so],check=True)
    fn=ct.CDLL(str(so.resolve())).triplets
    fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]
    fn.restype=ct.c_int
    return fn


def grouping(key):
    if key==0:return [6727,7973,8975,9266]
    g=pd.read_csv(base/'atlas-groups.csv').set_index('i')
    return list(map(int,g.loc[key,'indices'].split()))


def read_group(a,idx):
    frames=[]
    hashes=[]
    for i in idx:
        r=a.loc[i]
        assert available(r)
        b,sha=extract(a,i)
        frames.append(b)
        hashes.append(dict(tile=i,dp_id=r.dp_id,mjd=r.mjd,band=r['filter'],sha=sha,n=len(b)))
    return pd.concat(frames,ignore_index=True),pd.DataFrame(hashes)


def choose(a):
    v=vec(a.ra,a.dec)
    i,j=cKDTree(v).query_pairs(.85/AS,output_type='ndarray').T
    bad=abs(a.mjd.values[i]-a.mjd.values[j])>.31
    mask=np.ones(len(a),bool)
    mask[i[bad]]=mask[j[bad]]=False
    q=a[mask&a.V.between(15.8,23.6)&a.err.between(.001,.23)&(a.ell<.48)&(a.conf>32)&(a.flag==0)].copy()
    d=q[(q['shape'].between(-5.5,3.5))&(q.ell<.39)&(q.err<.175)&(q.V<23.1)].copy()
    print('positions',len(a),'isolated',sum(mask),'quality',len(q),'primary',len(d),flush=True)
    if len(d)>25000:
        d['priority']=d.V+5*d.err+abs(d['shape'])*.2
        d=d.nsmallest(25000,'priority')
    d=d.sort_values(['mjd','id']).reset_index(drop=True)
    d['utc']=d.mjd
    return d,q


def search(d,fn,w):
    center=lonlat(unit(vec(d.ra,d.dec).mean(axis=0)))
    xy=project(d[['ra','dec']].values,center)
    tt,idx=np.unique(d.mjd,return_inverse=True)
    o=observer(tt,site)@basis(vec(*center)).T
    o[:,:2]*=AS
    x=np.ascontiguousarray(np.column_stack([d.mjd,xy,o[idx],d.V]),dtype='f8')
    path=w/'triples.csv'
    c=np.zeros(3,dtype='i8')
    rc=fn(x.ctypes.data,len(d),str(path).encode(),c.ctypes.data)
    print('triples',c.tolist(),'status',rc,flush=True)
    if rc:raise ValueError('triplet cap')
    h=pd.read_csv(path)
    sets=set()
    for j in range(0,len(h),5000):
        sets.update(fourth(d,x,h.iloc[j:j+5000]))
    print('distinct sets',len(sets),flush=True)
    return sets,c


def solve_four(d,states):
    cat=Catalog()
    results=[]
    for j,idx in enumerate(sorted(states)):
        if j%100==0 and ((ROOT/'halt').exists() or (base/'stop').exists()):raise RuntimeError('paused')
        q=d.iloc[list(idx)]
        a=np.zeros(len(q),dtype=dtype)
        for col in ['mjd','ra','dec']:a[col]=q[col]
        a['code']=site
        arc=Arc(a)
        arc.sig[:]=.22
        z=arc.grid(nr=570,nv=17)
        if z is None:continue
        st,c,rms,lo,hi=z
        if rms>.36:continue
        y=Fit(a['mjd'],site,a['ra'],a['dec'],.22,epoch=arc.epoch).solve(st)
        e=elements(y.state)
        if e['a']<=0 or e['r']<27. or e['q']<7 or y.rms>.35:continue
        p=q.iloc[0]
        name,sep=cat.near(p.mjd,site,p.ra,p.dec,1)[0]
        results.append(dict(ids=' '.join(q.id),rms=y.rms,span=np.ptp(q.mjd),epoch=y.epoch,
            near=name,sep=sep,H=q.V.median()-10*np.log10(e['r']),V=q.V.median(),spread=np.ptp(q.V),
            **e,**dict(zip(cols,y.state))))
    return pd.DataFrame(results)


def one(a,key,fn):
    ids=grouping(key)
    w=base/f'field{key}'
    w.mkdir(exist_ok=True)
    raw,h=read_group(a,ids)
    h.to_csv(w/'hashes.csv',index=False)
    d,q=choose(raw)
    if key==0:
        control=pd.read_csv(saved/'vst-controls.csv')
        true=control[(control.name=='Gonggong')&(control.sep<1)]
        print('retained',d[d.id.isin(true.id)].id.tolist(),flush=True)
    d.to_csv(w/'chosen.csv.gz',index=False)
    links,c=search(d,fn,w)
    r=solve_four(d,links)
    if len(r):
        print(r[['rms','span','r','q','H','spread','near','sep']].sort_values('rms').head(10).round(4).to_string(index=False),flush=True)
        r.to_csv(w/'fits.csv',index=False)
        used=set(' '.join(r.ids).split())
        d[d.id.isin(used)].to_csv(w/'measured.csv',index=False)
    info=dict(key=key,raw=len(raw),primary=len(d),wide=len(q),trials=c.tolist(),sets=len(links),fits=len(r))
    (w/'done.json').write_text(json.dumps(info))
    print('done',info,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',type=int)
    p.add_argument('--minutes',type=int,default=0)
    p.add_argument('--force',action='store_true')
    z=p.parse_args()
    a=survey()
    fn=library()
    end=time.monotonic()+60*z.minutes
    seen=set()
    while True:
        for i in z.fields:
            if i in seen:continue
            if (base/f'field{i}'/'done.json').exists() and not z.force:
                seen.add(i)
                continue
            if (ROOT/'halt').exists() or (base/'stop').exists():raise SystemExit
            if all(available(a.loc[k]) for k in grouping(i)):
                seen.add(i)
                one(a,i,fn)
        if time.monotonic()>end or seen==set(z.fields):break
        time.sleep(43)
