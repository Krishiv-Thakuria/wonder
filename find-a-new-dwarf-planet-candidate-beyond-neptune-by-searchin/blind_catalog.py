"""Extract unseeded detections from CFHT images, retaining image provenance."""
from field_download import ROOT,fields
from pixels import sources,project,unproject,mad,calibrate,gaia_xy
from gaia import fetch_gaia
from sky import DATA,AS,norm
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
import warnings,time,json,argparse
import numpy as np,pandas as pd

def input_path(key,exp):
    return ROOT/key/f'{exp}p.fits'
def output_dir(key,exp):
    return ROOT/f'{key}-{exp}'
def wcs(h):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        return WCS(h.header,naxis=2)
def chip(h,ref,g,center,t,exp):
    d=sources(h.data)
    w=wcs(h)
    raw=project(w.all_pix2world(d[['x','y']].values,0),center)
    good=((d.sn>15)&(d.peak<30000)&(d.s>1)&(d.s<4)).values
    u,fit,ties,i,sc=calibrate(raw,good,ref)
    if ties.sum()<18 or max(sc)>.10:raise ValueError('poor Gaia tie')
    d['east'],d['north']=u.T
    d['ra'],d['dec']=unproject(u,center).T
    d['mjd']=t
    d['exp']=exp
    d['ccd']=h.name
    d['gaia']=np.where(ties,g.source_id.values[i],-1)
    zp=g.phot_g_mean_mag.values[i]+2.5*np.log10(d.flux.to_numpy())
    illum=ties&(g.bp_rp.values[i]>.6)&(g.bp_rp.values[i]<1.7)
    if illum.sum()<10:illum=ties
    zero=float(np.median(zp[illum]))
    d['mag']=zero-2.5*np.log10(d.flux)
    width=np.median(d.s.values[ties])
    d['width']=width
    meta=dict(exp=exp,ccd=h.name,n=len(d),ties=int(ties.sum()),rms=float(max(sc)),
              zp=zero,zp_mad=float(mad(zp[illum])),width=width,pixels=int(h.data.size))
    return d,fit,meta

def extract(key,exp):
    dest=output_dir(key,exp)
    if (dest/'peaks.csv').exists():return
    dest.mkdir(exist_ok=True)
    ra,dec,radius,_=fields[key]
    center=(ra,dec)
    g=fetch_gaia(ra,dec,round(radius*1.5+.01,4))
    g=g[(g.ruwe<1.4)&g.phot_g_mean_mag.between(13,20.9)].reset_index(drop=True)
    result=[]
    info=[]
    failures=[]
    with fits.open(input_path(key,exp),memmap=False) as hd:
        header=hd[0].header
        t=header['MJD-OBS']+header['EXPTIME']/172800.
        print(time.ctime(),key,exp,header.get('RUNID'),header.get('FILTER'),
              'reference',len(g),'detectors',len(hd)-1,flush=True)
        ref=gaia_xy(g,t,center)
        for h in hd:
            if not h.is_image or len(h.shape)!=2:continue
            if min(h.shape)<110 or np.prod(h.shape)<250000:
                failures.append((h.name,'edge'))
                continue
            try:
                d,fit,meta=chip(h,ref,g,center,t,exp)
            except (ValueError,IndexError,np.linalg.LinAlgError) as exc:
                failures.append((h.name,str(exc)[:75]))
                continue
            np.save(dest/(h.name+'.npy'),fit)
            info.append(meta)
            result.append(d)
    if not result:raise RuntimeError(str(failures))
    a=pd.concat(result,ignore_index=True)
    meta=pd.DataFrame(info)
    meta.to_csv(dest/'chips.csv',index=False)
    (dest/'missing.json').write_text(json.dumps(failures))
    a.to_csv(dest/'peaks.tmp',index=False)
    (dest/'peaks.tmp').replace(dest/'peaks.csv')
    print(time.ctime(),key,exp,'n',len(a),'chips',len(result),'Mpixels',round(meta.pixels.sum()/1e6,1),
          'matches',meta.ties.sum(),'width',round(meta.width.median(),3),'scatter',round(meta.rms.median(),4),
          'skip',failures[:4],flush=True)

def run(keys,wait=0):
    pending=[(key,exp) for key in keys for exp in fields[key][3]]
    deadline=time.monotonic()+wait
    while pending:
        for key,exp in pending.copy():
            if input_path(key,exp).exists():
                try:extract(key,exp)
                except Exception as exc:
                    print('failed',key,exp,repr(exc)[:200],flush=True)
                pending.remove((key,exp))
        if not pending or time.monotonic()>=deadline:break
        time.sleep(8)
    if pending:print('missing images',pending,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',choices=list(fields))
    p.add_argument('--wait',type=int,default=0,help='watch for new downloads for this many seconds')
    args=p.parse_args()
    run(args.fields,args.wait)
