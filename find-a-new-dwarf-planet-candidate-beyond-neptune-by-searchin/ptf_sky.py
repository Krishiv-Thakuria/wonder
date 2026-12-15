"""Search one-visit PTF light curves over multiple seasons."""
from ptf_single import *
from fink_archive import ecliptic
from pathlib import Path
from sky import vec,norm,AS
from scipy.spatial import cKDTree

sky=folder/'sky'
def original():
    yield 25.35,-3.63,1.24
    yield 189.80,27.60,1.39
    yield 205.37,18.97,1.39
    # High Galactic latitudes, with a series on either side of the ecliptic.
    for beta in [0.,8.,-7.,15.,-14.,23.]:
        for ra in (150.,170.,135.,191.,205.,216.,231.,14.,33.,42.,349.,126.,119.,55.,354.,199.,161.,221.):
            d=round(float(ecliptic(ra)+beta),5)
            if d<-22:continue
            yield ra,d,1.38

def centers():
    yield from original()
    # Smaller independent footprints where source densities limit the row count.
    for ra,dec,r in list(original())[1:]:
        yield ra,dec,.53

def sample(i):
    x,y,r=list(centers())[i]
    return light(x,y,r)

def prepare(a):
    b=a.drop_duplicates('sid').dropna(subset=['s_ra','s_dec','mag_auto','obsmjd']).copy()
    b['mjd']=b.obsmjd+30/86400.
    b['V']=b.mag_auto+np.where(b.fid==1,-.45,.31)
    b['ra'],b['dec']=b.s_ra,b.s_dec
    b=b.sort_values(['mjd','sid']).reset_index(drop=True)
    close=cKDTree(vec(b.ra,b.dec)).query_pairs(1.2/AS,output_type='ndarray')
    repeats=close[abs(b.mjd.values[close[:,0]]-b.mjd.values[close[:,1]])>.42]
    b=b.drop(index=np.unique(repeats))
    b=b[(b['flags']%256<4)&b.V.between(15.,21.65)&b.fwhm_image.between(1.10,5.00)].copy()
    b['id']='P'+b.sid.astype(str)
    return b.reset_index(drop=True)

def work(start,stop):
    sky.mkdir(exist_ok=True,parents=True)
    err=0
    for i in range(start,min(stop,len(list(centers())))):
        if (ROOT/'halt').exists() or (folder/'stop').exists() or (sky/'stop').exists():return
        if sum(f.stat().st_size for f in folder.rglob('*') if f.is_file())>248e6:return
        p=sky/f'{i:03d}.csv.gz'
        if p.exists():continue
        try:
            print('request',i,list(centers())[i],flush=True)
            a=sample(i)
            b=prepare(a)
            print('tile',i,'raw',len(a),'kept',len(b),'nights',b.mjd.astype(int).nunique(),'epochs',b.mjd.nunique(),flush=True)
            t=p.with_suffix('.partial')
            b.to_csv(t,compression='gzip',index=False)
            t.replace(p)
            err=0
        except Exception as e:
            err+=1
            print(type(e).__name__,str(e)[:138],flush=True)
            if err>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(32+70*err)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=20)
    a=p.parse_args()
    work(a.start,a.stop)
