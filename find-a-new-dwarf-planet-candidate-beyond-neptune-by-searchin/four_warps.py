"""Independent PS1 cutouts at the predictions of multi-field DECam solutions."""
from four_mixed import *
import vst_warps as warps
import vst_stack as stack
from orbit import Fit
def inputs(k):
    cap,i,j=map(int,k.split('-'))
    w=folder(cap)/f'{i:03d}'
    a=pd.read_csv(w/'check.csv').set_index('trial')
    r=a.loc[j]
    d=pd.read_csv(w/'members.csv')
    d=d[d.ref==r.ref].sort_values('mjd')
    return w,d,r
def orbit(k):
    w,d,r=inputs(k)
    g=Fit(d.mjd,site,d.ra,d.dec,.21,epoch=r.epoch,limits=(54500.,62000.)).solve(r[cols].values.astype(float))
    assert abs(g.rms-r.rms)<.001
    u=w/('warp-'+k)
    u.mkdir(exist_ok=True)
    return u,g
def test(k,limit,measure=False):
    warps.base=stack.base=mosaic
    stack.orbit=warps.orbit=orbit
    if not measure:warps.work(k,limit)
    else:
        w,d,r=inputs(k)
        stack.vref[k]=d.V.max()
        data=stack.experiment(k,limit)
        if data is not None:stack.report(k,*data)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',nargs='+')
    p.add_argument('--measure',action='store_true')
    p.add_argument('--limit',type=int,default=20)
    a=p.parse_args()
    for k in a.keys:
        if (ROOT/'halt').exists() or (mosaic/'stop').exists():break
        try:test(k,a.limit,a.measure)
        except Exception as err:
            print('problem',k,type(err).__name__,str(err)[:125],flush=True)
            if a.measure or getattr(getattr(err,'response',None),'status_code',0) in [401,403,429]:raise
        if not a.measure:time.sleep(22)
