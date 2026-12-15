"""PTF single-exposure point-source samples, independent of light curve grouping."""
from ptf_epoch import *
from ptf_select import site

def fields():
    yield (24.915,-3.857,.225,56234.,56274.)
    # Adjacent pointings across the same PTF field.
    for dx,dy in [(0,.48),(-.5,0),(-.5,.48),(.5,0),(.5,.48),(0,-.48),(-.5,-.48),(.5,-.48)]:
        yield (24.915+dx,-3.857+dy,.245,56234.,56274.)

def raw(i):
    x,y,r,lo,hi=list(fields())[i]
    q=f"""SELECT sid,ra,dec,pid,ccdid,nid,fid,obsmjd,exptime,ptffield,flags,sextractor,
        mag_auto,magerr_auto,fwhm_image,fwhmsex,x_image,y_image,class_star,limitmag FROM ptf_sources
        WHERE {cone(x,y,r)} AND obsmjd BETWEEN {lo:.7f} AND {hi:.7f}
        AND magerr_auto BETWEEN 0.001 AND 0.255 AND mag_auto BETWEEN 12 AND 22.3"""
    return query(q)

def clean(d):
    a=d.drop_duplicates('sid').copy()
    a['mjd']=a.obsmjd+a.exptime/172800.
    a['V']=a.mag_auto+np.where(a.fid==1,-.45,.31)
    a=a.sort_values(['mjd','sid']).reset_index(drop=True)
    ij=cKDTree(vec(a.ra,a.dec)).query_pairs(1.45/AS,output_type='ndarray')
    repeat=ij[np.abs(np.diff(a.mjd.values[ij],axis=1)).ravel()>.36]
    rm=np.unique(repeat)
    a=a.drop(index=rm)
    return a[(a['flags']%256<4)&a.V.between(15.,22.)&a.fwhm_image.between(.9,6.4)&
             a.x_image.between(18,2030)&a.y_image.between(18,4078)].reset_index(drop=True)

def collect(start,stop):
    errors=0
    for i in range(start,min(stop,len(list(fields())))):
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        if sum(f.stat().st_size for f in folder.rglob('*') if f.is_file())>166e6:return
        out=folder/f'f{i:03d}.csv'
        if out.exists():continue
        try:
            print('field',i,flush=True)
            d=raw(i)
            a=clean(d)
            print('source count',len(d),'cleaned',len(a),'epochs',a.pid.nunique(),'nights',a.nid.nunique(),flush=True)
            a.to_csv(out,index=False)
            errors=0
        except Exception as e:
            print(type(e).__name__,str(e)[:156],flush=True)
            errors+=1
            if errors>=2 or getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
        time.sleep(18+65*errors)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=9)
    a=p.parse_args()
    collect(a.start,a.stop)
