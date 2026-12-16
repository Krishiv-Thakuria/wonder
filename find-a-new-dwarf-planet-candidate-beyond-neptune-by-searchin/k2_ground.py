"""Forecast and extract a narrow set of W84 strips for the Kepler trial 486 parallax test."""
from k2_486 import *
from sky import observer,tdb
from decam_mosaiccache import Mosaic
from decam_g5july import header,block
from astropy.time import Time
from urllib3.exceptions import HTTPError
import json

earthdir=base/'ground'
def metadata():
    earthdir.mkdir(exist_ok=True)
    f=earthdir/'june.json'
    if not f.exists():
        fields=['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename','md5sum','proposal','instrument','EXPNUM']
        search=[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],['ra_center',267.1,269.8],
                ['dec_center',-29.9,-27.1],['EXPNUM',547270,550210]]
        r=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/',params={'limit':2000},
                        json={'outfields':fields,'search':search},timeout=(30,134))
        r.raise_for_status()
        assert isinstance(r.json(),list) and len(r.json())<2000
        f.write_bytes(r.content)
    a=pd.DataFrame(json.loads(f.read_bytes())[1:])
    a=a[a.archive_filename.str.endswith('_v1.fits.fz')].copy()
    a['mid']=Time(a.dateobs_center.to_list(),scale='utc',format='isot').mjd
    return a.set_index('EXPNUM',drop=False)

def earthview(t,states):
    times=np.atleast_1d(t)
    delta=tdb(times)[None]-states.epoch.to_numpy()[:,None]
    return predict(states[cols].to_numpy(),delta,observer(times,'W84'))[0]

def source(r):
    y=pd.read_csv(lead/'family.csv.gz')
    u=earthview(r.mid,y)[:,0]
    sky=np.stack(lonlat(u),axis=1)
    print(r.EXPNUM,len(y),'forecast extent',sky.min(axis=0),sky.max(axis=0),flush=True)
    return sky

def extract_strip(r,m,sky=None):
    if sky is None:sky=source(r)
    from k2_ground_headers import store
    store(m.path)
    d=earthdir/str(r.EXPNUM)
    d.mkdir(exist_ok=True)
    rows=[]
    with m.path.open('rb') as stream:
        a,primary,n=header(stream)
        assert n==0 and a['SIMPLE'] and int(a['EXPNUM'])==r.EXPNUM
        assert a['FILTER'].startswith('g') and abs(a['MJD-OBS']+a['EXPTIME']/172800.-r.mid)<.0001
        while stream.tell()<m.path.stat().st_size:
            if stop():raise SystemExit
            b,raw,n=header(stream)
            nx,ny=b['ZNAXIS1'],b['ZNAXIS2']
            assert b['ZIMAGE'] and 1900<=nx<=2150 and 3900<=ny<=4200
            ccd=b['CCDNUM']
            w=wcs(b)
            x,y=w.all_world2pix(sky,0,quiet=True).T
            margin=126
            good=(x>=-margin)&(x<nx+margin)&(y>=-margin)&(y<ny+margin)
            if not np.any(good):
                stream.seek(n,1)
                continue
            payload=raw+block(stream,n)
            total=np.frombuffer(payload,dtype='>u4').sum(dtype=np.uint64).item()
            while total>0xffffffff:total=(total&0xffffffff)+(total>>32)
            assert total==0xffffffff and 'CHECKSUM' in b
            with fits.open(io.BytesIO(primary+payload),memmap=False) as file:
                ext=file[1]
                w=wcs(ext.header)
                i=max(0,int(x[good].min())-margin)
                j=max(0,int(y[good].min())-margin)
                ix=min(nx,int(x[good].max())+margin+1)
                jy=min(ny,int(y[good].max())+margin+1)
                if min(jy-j,ix-i)<24:continue
                section=np.s_[j:jy,i:ix]
                im=ext.section[section].copy()
                hdr=w.slice(section).to_header(relax=True)
                meta=dict(EXPNUM=r.EXPNUM,CCDNUM=ccd,MJD=r.mid,EXPTIME=a['EXPTIME'],BAND='g',ARCHIVE=r.md5sum,
                     RAWCHECK=hex(total),CHECKSTR=b['CHECKSUM'],SHA256=hashlib.sha256(payload).hexdigest())
                for key in ['FWHM','FWHMPSF','MAGZERO','SEEING','SKYBRITE','SKYSIGMA','SATURATE','GAIN']:
                    if key in ext.header:meta[key]=ext.header[key]
                for key,val in meta.items():hdr[key]=val
                path=d/f'crop-{ccd}.fits'
                if not path.exists():fits.writeto(path,im,hdr,checksum=True)
                with fits.open(path,memmap=False) as h:
                    assert h[0].verify_checksum()==1 and h[0].header['SHA256']==meta['SHA256']
                    assert np.array_equal(h[0].data,im,equal_nan=True)
                print(ccd,i,j,im.shape,path.stat().st_size,flush=True)
                rows.append(dict(expnum=r.EXPNUM,md5=r.md5sum,ccd=ccd,x=i,y=j,width=ix-i,height=jy-j))
    if not rows:raise ValueError('no matching extensions')
    pd.DataFrame(rows).to_csv(d/'strips.csv',index=False)

def download(order):
    a=metadata()
    for n in order:
        if stop() or (earthdir/'stop').exists():return
        if (earthdir/str(n)/'strips.csv').exists():continue
        r=a.loc[n]
        assert r.ifilter.startswith('g')
        m=Mosaic(earthdir,r.md5sum)
        print('begin',n,r.md5sum,time.ctime(),flush=True)
        for attempt in range(3):
            try:
                m.download()
                extract_strip(r,m)
                m.complete()
                break
            except (requests.RequestException,HTTPError) as e:
                print('interruption',str(e)[:100],flush=True)
                if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429) or attempt==2:return
                time.sleep(160*(attempt+1))
        time.sleep(138)
if __name__=='__main__':download(list(map(int,sys.argv[1:])))
