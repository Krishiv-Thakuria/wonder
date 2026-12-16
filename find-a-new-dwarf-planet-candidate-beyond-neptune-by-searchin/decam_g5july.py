"""Check the 2021 return on the northern edge of the DECam footprint."""
from decam_g5four import *
from decam_marchstrip import header,wcs,fits,io,hashlib,re,time,requests,ROOT
import json
home=folder/'mixed'/'july'
def stop():return (ROOT/'halt').exists() or (home/'stop').exists()
def metadata():
    home.mkdir(exist_ok=True,parents=True)
    path=home/'metadata.json'
    if not path.exists():
        fields=['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename','md5sum','proposal','instrument','EXPNUM']
        search=[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],['ra_center',242.99,243.14],
                 ['dec_center',-21.22,-21.07],['exposure',99.,101.]]
        w=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/',params={'limit':2000},
                        json={'outfields':fields,'search':search},timeout=(30,134))
        w.raise_for_status()
        assert isinstance(w.json(),list) and len(w.json())<2000
        path.write_bytes(w.content)
    meta=pd.DataFrame(json.loads(path.read_bytes())[1:])
    a=pd.read_csv(dest/'later.csv')
    v=a[a.mid>59416.].merge(meta,on='dateobs_center',validate='one_to_one')
    assert len(v)==59
    # The archive field dateobs_center already refers to mid-exposure.
    v['mid']=Time(v.dateobs_center.to_list(),scale='utc',format='isot').mjd
    v['day']=np.floor(v.mid-.55).astype(int)
    x,r=data()
    f=solve(x,r)
    return plan(f,v.rename(columns={'EXPNUM':'expnum'})).sort_values('mid')
def block(stream,size):
    result=bytearray()
    while len(result)<size:
        if stop():raise SystemExit
        x=stream.read(min(262144,size-len(result)))
        if not x:raise ValueError(f'truncated extension {len(result)}/{size}')
        result.extend(x)
    return bytes(result)

def crop(r,limit=3,prefix='s30',get=requests.get):
    path=home/f'{prefix}-{r.expnum}.fits'
    if path.exists():return path
    assert re.fullmatch('[0-9a-f]{32}',r.md5sum)
    with get('https://astroarchive.noirlab.edu/api/retrieve/'+r.md5sum,stream=True,
                      headers={'Accept-Encoding':'identity'},timeout=(40,260)) as reply:
        reply.raise_for_status()
        print('size',reply.headers.get('Content-Length'),flush=True)
        stream=reply.raw
        a,primary,n=header(stream)
        assert n==0 and a['SIMPLE'] and int(a['EXPNUM'])==r.expnum
        assert a['FILTER'].startswith(r.band)
        mid=a['MJD-OBS']+a['EXPTIME']/172800.
        print('time',r.expnum,mid,r.mid,(mid-r.mid)*86400.,flush=True)
        if abs(mid-r.mid)>.00010:raise ValueError('timing')
        for j in range(limit+1):
            if stop():raise SystemExit
            b,raw,n=header(stream)
            nx,ny=b['ZNAXIS1'],b['ZNAXIS2']
            print('dimensions',nx,ny,flush=True)
            assert b['ZIMAGE'] and 1900<=nx<=2150 and 3900<=ny<=4200
            w=wcs(b)
            x,y=w.all_world2pix([[r.pra,r.pdec]],0,quiet=True)[0]
            ccd=b['CCDNUM']
            print('ccd',ccd,'pixel',round(x,2),round(y,2),flush=True)
            if ccd>limit:return
            if not (5.<x<nx-6 and 5.<y<ny-6):
                if ccd==limit:return
                block(stream,n)
                continue
            payload=raw+block(stream,n)
            assert len(payload)==len(raw)+n
            total=np.frombuffer(payload,dtype='>u4').sum(dtype=np.uint64).item()
            while total>0xffffffff:total=(total&0xffffffff)+(total>>32)
            assert total==0xffffffff and 'CHECKSUM' in b
            with fits.open(io.BytesIO(primary+payload),memmap=False) as file:
                h=file[1]
                w=wcs(h.header)
                i,k=max(round(x)-185,0),max(round(y)-185,0)
                im=h.section[k:k+371,i:i+371].copy()
                hdr=w.slice((slice(k,k+im.shape[0]),slice(i,i+im.shape[1]))).to_header(relax=True)
                meta=dict(EXPNUM=r.expnum,CCDNUM=ccd,MJD=mid,EXPTIME=a['EXPTIME'],BAND=r.band,ARCHIVE=r.md5sum,
                     RAWCHECK=hex(total),CHECKSTR=b['CHECKSUM'],SHA256=hashlib.sha256(payload).hexdigest(),
                     PREDRA=r.pra,PREDDEC=r.pdec)
                for key in ['FWHM','FWHMPSF','MAGZERO','SEEING','SKYBRITE','SKYSIGMA','SATURATE','GAIN']:
                    if key in h.header:meta[key]=h.header[key]
                for key,val in meta.items():hdr[key]=val
                fits.writeto(path,im,hdr,checksum=True)
            return path
def order(a):
    # Select images by date, filter and clock time before measuring any flux.
    for i in [0,-1,1]:
        for band in ['i','r','g']:
            for d,h in reversed(list(a[a.band==band].groupby('day'))):
                if len(h)>abs(i):yield h.iloc[i]
def run(count):
    if stop():return
    a=metadata()
    a[['expnum','dateobs_center','mid','day','band','md5sum','pra','pdec','major']].to_csv(home/'plan.csv',index=False)
    errors=0
    for i,r in enumerate(order(a)):
        if i>=count or stop():break
        print('target',i,r.expnum,r.band,round(r.mid,5),time.ctime(),flush=True)
        new=not (home/f's30-{r.expnum}.fits').exists()
        try:
            path=crop(r)
            if path:print('saved',path.name,path.stat().st_size,flush=True)
            else:print('off chip',flush=True)
            errors=0
        except (requests.RequestException,ValueError) as e:
            print(type(e).__name__,str(e)[:90],flush=True)
            errors+=1
            if errors>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        if i+1<count and new:time.sleep(74)
if __name__=='__main__':run(int(sys.argv[1]))
