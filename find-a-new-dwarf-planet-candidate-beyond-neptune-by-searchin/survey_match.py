"""Blind four-night matching of single-detection sources in independent sky fields."""
import argparse,ctypes as ct,subprocess,time,json
import numpy as np
import pandas as pd
from sky import AS,C,tdb,observer,vec,basis,norm
from survey_api import ROOT,write
from survey_download import fields
from pixels import project

def build(paired=False,wide=False):
    exe=ROOT/('survey_paired.so' if paired else 'survey_quad.so')
    if wide:exe=ROOT/'survey_wide.so'
    flags=['-DWITH_PAIR'] if paired else []
    exe.parent.mkdir(exist_ok=True,parents=True)
    subprocess.run(['c++',*flags,'-std=c++17','-O3','-shared','-fPIC','survey_quad.cpp','-o',str(exe)],check=True)
    f=ct.CDLL(str(exe.resolve())).quad
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f

def prepare(d,exp=None,wide=False):
    # Low S/N singletons can be real. Avoid cuts on the stellarity classifier.
    if wide:
        d=d[(d['flags']<=3)&d.mag.between(16,24.3)&d.err.between(.001,.20)&
            d.fwhm.between(.35,2.8)&(d.bsemi>.46*d.asemi)&(d.raerr<.45)&(d.decerr<.45)].copy()
    else:
        d=d[(d['flags']==0)&d.mag.between(16.5,24.15)&d.err.between(.003,.17)&
            d.fwhm.between(.48,2.35)&(d.bsemi>.56*d.asemi)&(d.raerr<.35)&(d.decerr<.35)].copy()
    d=d.rename(columns={'mjd':'start'})
    if exp is None:
        d['mjd']=d.start+45/86400
        d['V']=d.mag
        return d
    # Reject visits outside our DECam metadata sample and mismatched epochs.
    idx=np.searchsorted(exp.mjd.values,d.start.values)
    a=np.maximum(idx-1,0)
    b=np.minimum(idx,len(exp)-1)
    t=d.start.values
    i=np.where(abs(exp.mjd.values[a]-t)<abs(exp.mjd.values[b]-t),a,b)
    e=exp.iloc[i].reset_index(drop=True)
    d=d.reset_index(drop=True)
    ok=(abs(t-e.mjd.values)<.000005)&(norm(vec(d.ra,d.dec)-vec(e.ra,e.dec))*AS<1.25*3600)
    d['filter']=e['filter']
    d['expnum']=e.expnum
    d['seeing']=e.fwhm
    d['mjd']=e.mjd+e.exptime/172800.
    d['V']=d.mag+d['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.1})
    ratio=d.fwhm/d.seeing
    ok&=ratio.between(.43,1.95) if wide else ratio.between(.58,1.62)
    return d[ok].copy()

def coordinates(d,center):
    xy=project(d[['ra','dec']].values,center)
    v,ix=np.unique(d.mjd.values,return_inverse=True)
    b=basis(vec(*center))
    obs=observer(v,'W84')@b.T
    t=tdb(v)+obs[:,2]/C
    obs[:,:2]*=AS
    return np.ascontiguousarray(np.column_stack([t[ix],xy,obs[ix],d.V]),dtype='f8')

def run(fn,d,center,path,span=130.):
    p=coordinates(d,center)
    order=np.lexsort((p[:,1],p[:,0]))
    d=d.iloc[order].reset_index(drop=True)
    q=np.ascontiguousarray(p[order])
    cnt=np.zeros(5,dtype='i8')
    code=fn(q.ctypes.data,len(q),str(path).encode(),cnt.ctypes.data,span)
    if code:raise RuntimeError(('quad',code,cnt))
    return d,cnt

def search(fn,i,field,exp=None,sub='pairs'):
    start=time.monotonic()
    src=ROOT/'fields'/f'{i:04d}.csv.gz'
    dest=ROOT/sub
    dest.mkdir(exist_ok=True,parents=True)
    raw=pd.read_csv(src)
    d=prepare(raw,exp,wide=sub=="wide")
    if not len(d):
        print(i,'no measurements',flush=True)
        return
    path=dest/f'{i:04d}.csv'
    d,cnt=run(fn,d,field[:2],path)
    d.to_csv(dest/f'{i:04d}.sources.csv.bz2',index=False)
    q=pd.read_csv(path)
    if len(q):
        ids=q[['i','j','k','l']].to_numpy()
        q['span']=np.ptp(d.mjd.values[ids],axis=1)
        q['distance']=1/q.g
        q['Hrough']=np.mean(d.V.values[ids],axis=1)-10*np.log10(q.distance)
    write(path.with_suffix('.csv.gz'),q.to_csv(index=False).encode())
    path.unlink()
    stats=dict(tile=i,ra=field[0],dec=field[1],radius=field[2],raw=len(raw),
               kept=len(d),visits=d.mjd.nunique(),nights=d.mjd.astype(int).nunique(),
               endpoints=int(cnt[0]),admitted=int(cnt[1]),triples=int(cnt[2]),
               quads=int(cnt[3]),passed=int(cnt[4]))
    (dest/f'{i:04d}.json').write_text(json.dumps(stats))
    print(i,len(raw),len(d),cnt.tolist(),'sec',round(time.monotonic()-start,2),flush=True)

def watch(minutes=0,rough=False,paired=False,wide=False):
    if wide and (rough or paired):raise ValueError("wide uses four nights with precise times")
    fn=build(paired,wide)
    if rough:exp=None
    else:
        from survey_fields import exposures
        exp=exposures().sort_values('mjd').reset_index(drop=True)
    end=time.time()+minutes*60
    sub='wide' if wide else 'provisional' if rough else ('paired' if paired else 'pairs')
    failed=set()
    while True:
        for i,field in fields():
            if i in failed or (ROOT/sub/f'{i:04d}.json').exists():continue
            if not (ROOT/'fields'/f'{i:04d}.csv.gz').exists():continue
            try:search(fn,i,field,exp,sub)
            except Exception as ex:
                print('failed',i,repr(ex)[:150],flush=True)
                failed.add(i)
        if time.time()>=end or (ROOT/'halt').exists():break
        time.sleep(30)
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    cli.add_argument('--rough',action='store_true')
    cli.add_argument('--paired',action='store_true')
    cli.add_argument('--wide',action='store_true')
    a=cli.parse_args()
    watch(a.minutes,a.rough,a.paired,a.wide)
