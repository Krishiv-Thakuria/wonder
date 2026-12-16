"""Read the northernmost DECam CCDs from InstCal and keep small astrometric cutouts."""
from decam_endpoint import area,ROOT
import io,hashlib,requests,re,time,warnings
import numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning

def header(stream):
    raw=b''
    for _ in range(70):
        block=stream.read(2880)
        if len(block)!=2880:raise ValueError('short header')
        raw+=block
        if any(block[j:j+8]==b'END     ' for j in range(0,2880,80)):
            h=fits.Header.fromstring(raw)
            n=int(h['NAXIS'])
            if n>3:raise ValueError('axis count')
            size=abs(int(h['BITPIX']))//8 if n else 0
            for i in range(n):size*=int(h[f'NAXIS{i+1}'])
            size+=int(h.get('PCOUNT',0))
            if not 0<=size<65000000:raise ValueError('unexpected HDU size')
            return h,raw,((size+2879)//2880)*2880
    raise ValueError('unterminated header')

def read(r,p,limit=4):
    assert re.fullmatch(r'[0-9a-f]{32}',r.md5sum)
    url='https://astroarchive.noirlab.edu/api/retrieve/'+r.md5sum
    dst=p/f'{r.expnum}.fits'
    if dst.exists():return
    print('opening',r.expnum,r.pra,r.pdec,flush=True)
    with requests.get(url,stream=True,timeout=(30,140),headers={'Accept-Encoding':'identity'}) as res:
        res.raise_for_status()
        s=res.raw
        h,primary,n=header(s)
        assert h['SIMPLE'] and n==0 and int(h['EXPNUM'])==r.expnum
        for j in range(limit):
            if (ROOT/'halt').exists():return
            b,raw,n=header(s)
            assert b.get('ZIMAGE') and b['ZNAXIS1']<=4500 and b['ZNAXIS2']<=4500
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',FITSFixedWarning)
                wc=WCS(b,naxis=2)
                xx,yy=wc.all_world2pix([[r.pra,r.pdec]],0,quiet=True)[0]
            print('detector',j,b.get('EXTNAME'),b.get('CCDNUM'),np.round([xx,yy]),n,flush=True)
            data=s.read(n)
            if len(data)!=n:raise ValueError('truncated CCD')
            if not (0<=xx<b['ZNAXIS1'] and 0<=yy<b['ZNAXIS2']):continue
            # A partial read cannot verify the full mosaic MD5. Check the
            # individual FITS extension when a checksum is supplied.
            blob=primary+raw+data
            with fits.open(io.BytesIO(blob),disable_image_compression=True) as hd:
                status=hd[1].verify_checksum()
                if status==0:raise ValueError('invalid extension checksum')
            with fits.open(io.BytesIO(blob),memmap=False) as hd:
                chip=hd[1]
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore',FITSFixedWarning)
                    w=WCS(chip.header,naxis=2)
                    x,y=w.all_world2pix([[r.pra,r.pdec]],0,quiet=True)[0]
                i=max(0,round(x)-172)
                k=max(0,round(y)-172)
                a=chip.section[k:min(k+345,chip.shape[0]),i:min(i+345,chip.shape[1])].copy()
                hdr=w.slice((slice(k,k+len(a)),slice(i,i+a.shape[1]))).to_header(relax=True)
                hdr['EXPNUM']=r.expnum
                hdr['CCDNUM']=int(b['CCDNUM'])
                hdr['EXTCHECK']=status
                hdr['MJD']=r.mid
                hdr['FWHM']=r.fwhm
                hdr['ARCHIVE']=r.md5sum
                hdr['SHA256']=hashlib.sha256(raw+data).hexdigest()
                fits.writeto(dst,a,hdr,checksum=True)
                print('cut',r.expnum,x-i,y-k,a.shape,status,flush=True)
                return True
    print('outside tested detectors',r.expnum,flush=True)
    return False

def batch(nums):
    w=area/'4'/'106231_13010'/'broad'
    p=w/'chips'
    p.mkdir(exist_ok=True)
    d=pd.read_csv(w/'pixels.csv')
    bad=0
    for num in nums:
        if (ROOT/'halt').exists() or (p/'stop').exists():break
        if (p/f'{num}.fits').exists():continue
        r=next(d[d.expnum==num].itertuples())
        try:
            read(r,p)
            bad=0
        except (requests.RequestException,ValueError) as e:
            bad+=1
            print(str(e)[:95],flush=True)
            if bad>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        time.sleep(78)
if __name__=='__main__':batch([899120,891070,891871,898791,899121,891069,891453,898790])
