"""Cache just the DECam detector covering a prediction from an InstCal file."""
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from sky import DATA
import requests,numpy as np,pandas as pd,time,os,warnings

def retrieve(row,timeout=980,folder=DATA):
    dest=folder/(row.id+'.target.fits')
    if dest.exists() or dest.with_suffix('.miss').exists(): return
    tmp=folder/(row.id+'.partial')
    # The archive endpoint can return a full mosaic even with Range requests.
    url='https://astroarchive.noirlab.edu/api/retrieve/'+row.md5sum
    start=tmp.stat().st_size if tmp.exists() else 0
    with requests.get(url,stream=True,timeout=(25,timeout),headers={'Range':f'bytes={start}-'} if start else {}) as res:
        res.raise_for_status()
        if res.status_code==200: start=0
        size=int(res.headers['Content-Length'])+start
        if size>1400000000: raise ValueError('Unexpected size')
        print(time.ctime(),row.id,'MB',round(size/1.e6),flush=True)
        with tmp.open('ab' if start else 'wb') as fp:
            for part in res.iter_content(262144):
                fp.write(part)
        if tmp.stat().st_size!=size: raise ValueError('incomplete')
    import hashlib
    with tmp.open('rb') as fp:
        if hashlib.file_digest(fp,'md5').hexdigest()!=row.md5sum: raise ValueError('bad archive MD5')
    with fits.open(tmp,memmap=False) as hd:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            for h in hd[1:]:
                if not h.is_image or len(h.shape)!=2:continue
                w=WCS(h.header,naxis=2)
                x,y=w.all_world2pix([[row.pred_ra,row.pred_dec]],0,quiet=True)[0]
                if 0<=x<h.shape[1] and 0<=y<h.shape[0]:
                    print('hit',h.name,round(x),round(y),flush=True)
                    fits.PrimaryHDU(h.data,header=h.header).writeto(dest,overwrite=True,output_verify='silentfix')
                    break
            else:
                print('off chip',flush=True)
                dest.with_suffix('.miss').write_text('off chip\n')
    tmp.unlink()

def subset():
    d=pd.read_csv(DATA/'W84.csv')
    d=d[d.id.str.contains('_v1')&(d.dist<1.11)]
    return d.assign(priority=np.where(d.band=='VR',0,np.where(d.band=='i',1,np.where(d.band=='z',2,3)))).sort_values(['priority','dist'])

if __name__=='__main__':
    for row in subset().itertuples():
        for attempt in range(2):
            try:
                retrieve(row)
                break
            except Exception as e:
                print(row.id,repr(e),flush=True)
                time.sleep(40)
        time.sleep(4)
