"""Check an entire InstCal mosaic against its archive digest and keep a local subimage."""
from decam_endpointpixels import *
from decam_angulargraph import work
from plane_chips import find_archive
from sky import AS,norm,vec
from decam_endpointstack import controls,at,mad,gaussian_filter
folder=work/'1517'/'match-2026-FP35'/'joint'/'images'

def fetch(r,p,get=requests.get):
    src=find_archive(p,r)
    if src is None:raise ValueError('missing archive record')
    key=src.md5sum
    assert re.fullmatch('[0-9a-f]{32}',key)
    url='https://astroarchive.noirlab.edu/api/retrieve/'+key
    h=hashlib.md5()
    whole=hashlib.sha256()
    name=p/f'full-{r.expnum}.fits'
    if name.exists():return name
    result=None
    class Reader:
        count=0
        def read(self,size):
            if (ROOT/'halt').exists() or (p/'stop').exists():raise SystemExit
            block=stream.read(size)
            self.count+=len(block)
            if self.count>510000000:raise ValueError('size')
            h.update(block)
            whole.update(block)
            return block
    with get(url,stream=True,headers={'Accept-Encoding':'identity'},timeout=(35,228)) as reply:
        reply.raise_for_status()
        stream=reply.raw
        f=Reader()
        a,primary,n=header(f)
        assert n==0 and a['SIMPLE'] and int(a['EXPNUM'])==r.expnum,(n,a.get('EXPNUM'),r.expnum)
        print('reading',key,r.expnum,reply.headers.get('Content-Length'),flush=True)
        for j in range(62):
            b,raw,n=header(f)
            data=f.read(n)
            assert len(data)==n and b['ZIMAGE'],(j,n,len(data),b.get('ZIMAGE'))
            if j%5==0:print(j,f.count,flush=True)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',FITSFixedWarning)
                w=WCS(b,naxis=2)
                x,y=w.all_world2pix([[r.ra0,r.dec0]],0,quiet=True)[0]
            if 0<=x<b['ZNAXIS1'] and 0<=y<b['ZNAXIS2']:
                assert b['ZNAXIS1']<=4500 and b['ZNAXIS2']<=4500
                payload=raw+data
                total=np.frombuffer(payload,dtype='>u4').sum(dtype=np.uint64).item()
                while total>0xffffffff:total=(total&0xffffffff)+(total>>32)
                print('chip',b['CCDNUM'],'raw ones complement sum',hex(total),flush=True)
                result=(primary+payload,b,total,hashlib.sha256(payload).hexdigest())
                break
        while f.read(1048576):
            if f.count%25000000<1048576:print('digest',f.count,flush=True)
    assert h.hexdigest()==key,'mosaic checksum mismatch'
    print('archive digest verified',f.count,whole.hexdigest(),flush=True)
    if result is None:return
    blob,b,total,sha=result
    with fits.open(io.BytesIO(blob),disable_image_compression=True) as hd:
        check=hd[1].verify_checksum()
    with fits.open(io.BytesIO(blob),memmap=False) as hd:
        chip=hd[1]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(chip.header,naxis=2)
            x,y=w.all_world2pix([[r.ra0,r.dec0]],0,quiet=True)[0]
        i,k=max(0,round(x)-172),max(0,round(y)-172)
        a=chip.section[k:min(k+345,chip.shape[0]),i:min(i+345,chip.shape[1])].copy()
        hdr=w.slice((slice(k,k+len(a)),slice(i,i+a.shape[1]))).to_header(relax=True)
        for t,v in dict(EXPNUM=r.expnum,MJD=r.mid,FWHM=r.fwhm,CCDNUM=b['CCDNUM'],EXTCHECK=check,
                 RAWCHECK=hex(total),ARCHIVE=key,SHA256=sha,FULLSHA=whole.hexdigest(),MD5OK=True).items():hdr[t]=v
        fits.writeto(name,a,hdr,checksum=True)
    return name

def score(name,r):
    with fits.open(name) as hd:
        h=hd[0].header
        assert h['MD5OK'] and hd[0].verify_checksum()==1 and h['EXPNUM']==r.expnum
        w=WCS(h,naxis=2)
        im=hd[0].data.astype(float)
    sigma=r.fwhm/.263/2.355
    good=np.isfinite(im)&(im!=0.)
    a=np.where(good,im-np.median(im[good]),0.)
    sm=gaussian_filter(a,sigma)-gaussian_filter(a,4.5*sigma)
    sky=sm[19:-19:5,19:-19:5]
    coords=[r.ra0,r.dec0]+controls()/3600./[np.cos(np.radians(r.dec0)),1.]
    x,y=w.all_world2pix(coords,0,quiet=True).T
    v=(at(sm,x,y)-np.median(sky))/mad(sky.ravel())
    print(r.expnum,'score',v[0],'control exceedances',sum(v[1:]>=v[0]),len(v)-1,flush=True)
    return v

if __name__=='__main__':
    import sys
    for num in sys.argv[1:]:
        if (ROOT/'halt').exists() or (folder/'stop').exists():break
        r=next(x for x in pd.read_csv(folder/'forecast.csv').itertuples() if x.expnum==int(num))
        n=fetch(r,folder)
        if n:score(n,r)
