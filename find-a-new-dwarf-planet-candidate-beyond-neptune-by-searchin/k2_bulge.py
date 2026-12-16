"""Inspect individual calibrated K2 C9 bulge channels for a shift-and-stack search."""
from survey_api import ROOT
from sky import AS,norm,vec,basis,dot,unit,lonlat,C,SYSTEM
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
import re,time,requests,io,hashlib,warnings,sys
import numpy as np,pandas as pd
from pathlib import Path
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter,map_coordinates,minimum_filter,maximum_filter
base=ROOT/'k2c9'
site='https://archive.stsci.edu/hlsps/k2superstamp/c9/'

def stop():return (ROOT/'halt').exists() or (base/'stop').exists()

def inventory(name):
    assert re.fullmatch(r'ch(3[012]|49|52)-c9[12]',name)
    d=base/name
    d.mkdir(exist_ok=True,parents=True)
    f=d/'index.html'
    if not f.exists():
        r=requests.get(site+name+'/',timeout=(30,145))
        r.raise_for_status()
        assert r.text.startswith('<!DOCTYPE')
        f.write_bytes(r.content)
    files=re.findall(r'href="(hlsp_k2superstamp_[a-z0-9_.-]+\.fits)"',f.read_text())
    assert len(files)>100
    return d,sorted(files)

def read(name,filename):
    assert re.fullmatch(r'hlsp_k2superstamp_[a-z0-9_.-]+\.fits',filename)
    if stop():raise SystemExit
    # Only the primary header and the first image HDU are needed.
    count=4999680
    with requests.get(site+name+'/'+filename,headers={'Range':f'bytes=0-{count-1}','Accept-Encoding':'identity'},
            stream=True,timeout=(35,175)) as r:
        r.raise_for_status()
        if r.status_code==206:assert r.headers['Content-Range'].startswith(f'bytes 0-{count-1}/')
        raw=r.raw.read(count)
        if not raw.startswith(b'SIMPLE') or len(raw)!=count:raise ValueError('short response')
    with fits.open(io.BytesIO(raw),lazy_load_hdus=True,memmap=False) as hd:
        ext=hd[1];h=ext.header
        assert h['EXTNAME'].strip().upper()=='IMAGE' and h['TIMESYS'].strip()=='TDB'
        assert h['NAXIS']==2 and h['BUNIT']=='electrons/s'
        end=ext.fileinfo()['datLoc']+ext.fileinfo()['datSpan']
        assert end<=len(raw)
        if 'CHECKSUM' in h:assert ext.verify_checksum()==1
        if 'DATASUM' in h:assert ext.verify_datasum()==1
        a=ext.data.astype('f4')
        bjd=h['BJDREFI']+h.get('BJDREFF',0.)+.5*(h['TSTART']+h['TSTOP'])
        assert abs(float(filename.split('-bjd')[1].split('_')[0])-bjd)<.00012
        return a,h.copy(),hashlib.sha256(raw[:end]).hexdigest(),bjd

def wcs(h):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        return WCS(h,naxis=2)

def survey(names):
    for name in names:
        if stop():break
        try:
            d,files=inventory(name)
            pos=int(.634*len(files))
            f=d/'sample.npz'
            if not f.exists():
                print('download',name,len(files),pos,files[pos],flush=True)
                a,h,key,bjd=read(name,files[pos])
                np.savez_compressed(f,image=a,header=h.tostring(),sha256=key,bjd=bjd,index=pos,filename=files[pos])
            with np.load(f,allow_pickle=False) as data:
                a=data['image'];h=fits.Header.fromstring(str(data['header']))
            valid=np.isfinite(a)&(a!=0)
            y,x=np.where(valid)
            hst=np.histogram2d(y,x,bins=(7,7),range=[(0,a.shape[0]),(0,a.shape[1])])[0]
            print('area',name,a.shape,int(valid.sum()),'quality',h['QUALITY'],'percentiles',
                  np.round(np.percentile(a[valid],[5,25,50,75,90,99]),2),'center',wcs(h).all_pix2world([[x.mean(),y.mean()]],0)[0],flush=True)
            print(np.round(hst/1000).astype(int),flush=True)
        except (requests.RequestException,ValueError,AssertionError,OSError,KeyError) as e:
            print('failed',name,type(e).__name__,str(e)[:120],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        time.sleep(34)
if __name__=='__main__':survey([f'ch{k}-c92' for k in (31,30,32,49,52)])
