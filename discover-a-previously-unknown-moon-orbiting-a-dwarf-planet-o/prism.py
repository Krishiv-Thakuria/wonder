"""Fetch NIRSpec prism SCI and DQ planes for the large GO 2418 sample."""
from webb import *
import re
from astropy.io import fits
import numpy as np
def inventory():
    path=cache/'prism.json'
    if not path.exists():path.write_bytes(mast({'obs_collection':['JWST'],'proposal_id':['2418']}))
    rs=json.loads(path.read_bytes())['data']
    pairs=[(r['target_name'],r['obs_id']) for r in rs if r['instrument_name']=='NIRSPEC/IFU' and re.fullmatch('jw02418-o[0-9]+_t[0-9]+_nirspec_prism-clear',r['obs_id'])]
    return sorted(pairs,key=lambda v:(v[0] not in ['2003FY128','2004UX10','2005QU182','2002TC302','2005RN43','2002UX25','2007UK126','2003MW12','2004NT33'],v))
def file(name,obs):
    simple=cache/(name+'.fits')
    return simple if simple.exists() and (name,obs) in cubes() else cache/(obs+'.npz')
def download(pair):
    name,obs=pair
    path=file(name,obs)
    if path.exists():return
    url='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/'+obs+'_s3d.fits'
    try:
        pos=0
        out={}
        for i in range(4):
            b=part(url,pos,pos+57600)
            end=next(j for j in range(0,len(b),80) if b[j:j+8]==b'END     ')
            pos+=(end//2880+1)*2880
            hdr=fits.Header.fromstring(b[:end+80].decode())
            size=abs(hdr['BITPIX'])//8
            shape=tuple(hdr[f'NAXIS{a}'] for a in range(hdr['NAXIS'],0,-1))
            n=int(np.prod(shape))*size if shape else 0
            kind=hdr.get('EXTNAME','')
            if kind in ('SCI','DQ'):
                assert n<50000000 and size==4
                raw=b"".join(part(url,start,min(start+3000000,pos+n)) for start in range(pos,pos+n,3000000))
                a=np.frombuffer(raw,dtype='>f4' if kind=='SCI' else '>i4').reshape(shape)
                if kind=='SCI':
                    out['wave']=hdr['CRVAL3']+(1+np.arange(len(a))-hdr['CRPIX3'])*hdr['CDELT3']
                    out['img']=a.astype('float32')
                    out['header']=hdr.tostring()
                else:
                    out['bad']=(a&1)!=0
                    break
            pos+=((n+2879)//2880)*2880
        assert 'bad' in out and 'img' in out
        np.savez_compressed(path,**out)
        print('ok',name,obs,flush=True)
    except Exception as e:print('ERROR',name,obs,str(e),flush=True)
    time.sleep(3)
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(2) as ex:list(ex.map(download,inventory()))
