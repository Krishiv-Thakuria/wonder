"""A sparse time series on a large contiguous piece of the C9 bulge mosaic."""
from k2_bulge import *
from urllib3.exceptions import HTTPError

name='ch31-c92'
root=base/name/'visits'

def trajectory():
    table=pd.read_csv(base/'kepler.csv')
    return CubicSpline(table.tdb.to_numpy(),table[['x','y','z']].to_numpy(),extrapolate=False)

def observer_time(bjd,h,curve):
    t=bjd-2400000.5
    if h.get('RA_OBJ') is None or h.get('DEC_OBJ') is None:
        raise ValueError('missing reference direction, QUALITY='+str(h.get('QUALITY')))
    u=vec(h['RA_OBJ'],h['DEC_OBJ'])
    for _ in range(3):
        t=bjd-2400000.5-dot(curve(t),u)/C
    assert np.isfinite(t)
    return t

def keys():
    # Spread 96 visits over six days. Interleave the first pass for coverage.
    select=np.arange(96)
    k=1610+3*select+np.random.default_rng(52031).integers(0,3,len(select))
    order=np.r_[select[::3],select[1::3],select[2::3]]
    return k[order]

def encode(a):
    # Integer rounding adds < 0.1 e-/s RMS at 2500 e-/s. Mask bright pixels.
    use=(a>0)&(a<33000.)&np.isfinite(a)
    return np.round(355.*np.sqrt(np.where(use,a,0.))).astype(np.uint16)

def load(path):
    with np.load(path,allow_pickle=False) as d:
        h=fits.Header.fromstring(str(d['header']))
        a=d['encoded'].astype('f4')
        if 'origin' in d:
            i,j=d['origin']
            full=np.zeros((h['NAXIS2'],h['NAXIS1']),'f4')
            full[i:i+a.shape[0],j:j+a.shape[1]]=a
            a=full
        a[a==0]=np.nan
        return (a/355.)**2,h,float(d['tdb'])

def collect():
    directory,files=inventory(name)
    root.mkdir(exist_ok=True)
    traj=trajectory()
    print('selected',len(keys()),files[keys().min()],files[keys().max()],flush=True)
    failures=0
    for k in keys():
        if stop() or (root/'stop').exists():return
        f=root/f'{k}.npz'
        if f.exists():continue
        if sum(x.stat().st_size for x in root.glob('*.npz'))>230_000_000:return
        try:
            a,h,s,bjd=read(name,files[k])
            code=h['QUALITY']
            if h.get('RA_OBJ') is None or h.get('DEC_OBJ') is None:
                print('no direction',k,code,np.isfinite(a).sum(),time.ctime(),flush=True)
                time.sleep(24)
                continue
            t=observer_time(bjd,h,traj)
            encoded=encode(a)
            tmp=f.with_suffix('.part')
            with tmp.open('wb') as g:
                np.savez_compressed(g,encoded=encoded,header=h.tostring(),sha256=s,bjd=bjd,tdb=t,
                        index=k,filename=files[k],quality=code)
            with np.load(tmp,allow_pickle=False) as z:assert np.array_equal(encoded,z['encoded'])
            tmp.replace(f)
            print(k,code,np.count_nonzero(encoded),round(t,6),f.stat().st_size,time.ctime(),flush=True)
            failures=0
        except (ValueError,KeyError,AssertionError,OSError,HTTPError,requests.RequestException) as e:
            failures+=1
            print('interrupted',k,type(e).__name__,str(e)[:98],time.ctime(),flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429) or failures>=3:return
            time.sleep(71)
        time.sleep(24)
if __name__=='__main__':collect()
