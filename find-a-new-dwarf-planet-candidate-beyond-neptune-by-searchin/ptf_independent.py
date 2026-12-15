"""Predict matched Pan-STARRS exposures for the small PTF cones."""
from ptf_repeat import sky,ROOT,site,cols,Fit,pd,np,time,argparse
import vst_warps as warps
import vst_stack as stack
from pathlib import Path
dest=sky/'independent'
saved=Path('measurements')
def inputs(k):
    tile,num=divmod(k,1000)
    w=sky/f'{tile:03d}'
    u=pd.read_csv(w/'used.csv')
    b=pd.read_csv(w/'confirmed.csv').set_index('case').loc[num]
    d=u[u.case==num].sort_values('mjd')
    return d,b
def orbit(k):
    d,b=inputs(k)
    g=Fit(d.mjd,site,d.ra,d.dec,.26,epoch=b.epoch,limits=(54500.,62000.)).solve(b[cols].to_numpy(float))
    assert abs(b.rms-g.rms)<.001
    w=dest/str(k)
    w.mkdir(exist_ok=True,parents=True)
    return w,g
def test(keys,limit,measure):
    warps.orbit=stack.orbit=orbit
    stack.base=warps.base=dest
    dest.mkdir(exist_ok=True,parents=True)
    for k in keys:
        if (ROOT/'halt').exists() or (sky/'stop').exists() or (dest/'stop').exists():return
        if sum(f.stat().st_size for f in dest.rglob('*') if f.is_file())>65e6:return
        try:
            if measure:
                a,b=inputs(k)
                stack.vref[k]=max(a.V)
                m=stack.experiment(k,limit)
                if m is not None:stack.report(k,*m)
            else:warps.work(k,limit)
        except Exception as e:
            print(k,type(e).__name__,str(e)[:125],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
            if measure:raise
        if not measure:time.sleep(23)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=18)
    p.add_argument('--measure',action='store_true')
    p.add_argument('keys',type=int,nargs='+')
    a=p.parse_args()
    test(a.keys,a.limit,a.measure)
