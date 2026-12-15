"""A second DECam catalog with single-exposure dates and magnitudes."""
from delve_visit import *
from sky import AS,vec,norm
from scipy.spatial import cKDTree
def condition():
    # nepochs is zero in unobserved bands. Best exposures can occur on
    # different nights, so restrict the primary search to one visit total.
    n='+'.join('nepochs_'+b for b in 'griz')
    h=' or '.join(f'(nepochs_{b}=1 and mag_psf_{b} between 16.0 and 23.6 and magerr_psf_{b} between .001 and .22 and flags_{b}<=3)' for b in 'griz')
    return f'and ({n})=1 and ({h})'
def filter_one(d):
    samples=[]
    assert (d.filter(regex='^nepochs_').sum(axis=1)==1).all()
    for b,cor in zip('griz',[-.44,.31,.57,.72]):
        v=d[d['nepochs_'+b]==1].copy()
        x=v[['quick_object_id','ra','dec','mjd_obs']].copy()
        x['filter']=b
        for k in ('expnum','exptime','mag_psf','magerr_psf','extended_class','flags','a_image','b_image'):
            x[k]=v[k+'_'+b]
        x['mjd']=x.mjd_obs+x.exptime/172800
        x['V']=x.mag_psf+cor
        x['id']='D'+x.quick_object_id.astype(str)
        samples.append(x)
    a=pd.concat(samples,ignore_index=True).sort_values(['mjd','id']).drop_duplicates('id')
    return a.reset_index(drop=True)
def fields():
    yield 315.045,-17.89,.21
    yield 315.,-18.795,.60
    yield 53.615,-29.68,.53
    yield 126.9,22.2,.53
    yield 333.68,-11.84,.57
    yield 337.6,-10.6,.53
    yield 334.6,-15.59,.53
    yield 53.12,-27.80,.44
    yield 35.8,-4.8,.5
def read(i):
    return filter_one(get(sql(*list(fields())[i],condition())))
def run(start,stop):
    dest.mkdir(exist_ok=True,parents=True)
    err=0
    for i in range(start,min(stop,len(list(fields())))):
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        if sum(f.stat().st_size for f in dest.glob('*.gz'))>75e6:return
        try:
            print('request',i,list(fields())[i],flush=True)
            d=read(i)
            print('field',i,'n',len(d),'dates',d.mjd.astype(int).nunique(),'exposures',d.expnum.nunique(),
                  'years',d.groupby(np.floor((d.mjd-51544)/365.25)).size().to_dict(),flush=True)
            err=0
        except Exception as e:
            print(type(e).__name__,str(e)[:150],flush=True)
            err+=1
            if err>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(75+90*err)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=9)
    a=p.parse_args()
    run(a.start,a.stop)
