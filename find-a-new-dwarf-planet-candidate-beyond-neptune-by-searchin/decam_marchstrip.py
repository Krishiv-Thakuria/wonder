"""Resample the one-dimensional 2016 prediction region instead of a single position."""
from decam_junesearch import p,ROOT,predict,statecols,tdb,observer,AS,unit,vec,norm,basis,lonlat
from decam_endpointpixels import header,fits,WCS,FITSFixedWarning,warnings,hashlib,re,requests,io,time,np,pd
from plane_chips import find_archive
from scipy.ndimage import map_coordinates
from pathlib import Path
import sys
home=p/'march'
scale=.264

def frame(s):
    t=np.array([57454.88])
    sky=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0][:,0]
    c=unit(sky.mean(axis=0))
    b=basis(c)[:2]
    axis=np.linalg.eigh(np.cov(sky@b.T*AS,rowvar=False))[1][:,-1]@b
    if axis@b[0]<0:axis=-axis
    q=np.array([axis,np.cross(c,axis),c])
    points=xy(q,sky)
    xmin,xmax=np.floor(points[:,0].min())-180,np.ceil(points[:,0].max())+180
    height=170
    return q,int(xmin),int(xmax),height
def xy(q,pts):
    a=pts@q.T
    return AS/scale*a[...,:2]/a[...,2:3]
def sky(q,x,y):
    return unit(q[2]+scale/AS*(np.asarray(x)[...,None]*q[0]+np.asarray(y)[...,None]*q[1]))
def wcs(hdr):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        return WCS(hdr,naxis=2)
def project(w,pts):
    a,d=lonlat(pts.reshape(-1,3))
    return w.all_world2pix(np.c_[a,d],0,quiet=True).reshape(pts.shape[:-1]+(2,))
class Reader:
    def __init__(self,stream):
        self.stream=stream
        self.count=0
        self.md5=hashlib.md5()
        self.sha=hashlib.sha256()
    def read(self,n):
        if (ROOT/'halt').exists() or (home/'stop').exists():raise SystemExit
        block=self.stream.read(n)
        self.count+=len(block)
        if self.count>510000000:raise ValueError('oversize')
        self.md5.update(block);self.sha.update(block)
        return block
def process(r,grid,get=requests.get):
    q,left,right,h=grid
    path=home/f'{r.expnum}.npz'
    if path.exists():return
    src=find_archive(home,r)
    if src is None:raise ValueError('absent archive record')
    key=src.md5sum
    assert re.fullmatch('[0-9a-f]{32}',key)
    url='https://astroarchive.noirlab.edu/api/retrieve/'+key
    print('shape',h*2+1,right-left,flush=True)
    im=np.zeros((h*2+1,right-left),np.float32)
    chip=np.zeros(im.shape,np.int16)
    edge=np.zeros(im.shape,np.float32)
    meta=[]
    with get(url,stream=True,headers={'Accept-Encoding':'identity'},timeout=(30,230)) as reply:
        reply.raise_for_status()
        f=Reader(reply.raw)
        a,primary,n=header(f)
        assert n==0 and a['SIMPLE'] and int(a['EXPNUM'])==r.expnum
        length=int(reply.headers['Content-Length'])
        assert 0<length<510000000 and length%2880==0
        track=[]
        targets=pd.read_csv('measurements/g5-four/mosaic.csv').set_index('expnum')
        target=targets.loc[r.expnum]
        for j in range(62):
            if f.count==length:break
            b,raw,n=header(f)
            buf=f.read(n)
            if not b['ZIMAGE'] or len(buf)!=n:raise ValueError('short compressed image')
            if j%5==0:print('extension',j,f.count,flush=True)
            w=wcs(b)
            nx,ny=b['ZNAXIS1'],b['ZNAXIS2']
            assert nx<=4500 and ny<=4500
            x0,y0=w.all_world2pix([[target.pra,target.pdec]],0,quiet=True)[0]
            track.append((int(b['CCDNUM']),x0,y0,min(x0,y0,nx-1-x0,ny-1-y0)))
            sample=np.arange(left,right+96,96)
            x,y=project(w,sky(q,sample,np.zeros(len(sample)))).T
            ok=(x>-h-130)&(x<nx+h+130)&(y>-h-130)&(y<ny+h+130)
            if not ok.any():continue
            start=max(left,sample[ok][0]-130)
            end=min(right,sample[ok][-1]+130)
            digest=hashlib.sha256(raw+buf).hexdigest()
            total=np.frombuffer(raw+buf,dtype='>u4').sum(dtype=np.uint64).item()
            while total>0xffffffff:total=(total&0xffffffff)+(total>>32)
            if total!=0xffffffff:raise ValueError('extension checksum')
            with fits.open(io.BytesIO(primary+raw+buf),memmap=False) as hd:
                data=hd[1].data.astype(float)
                w=wcs(hd[1].header)
            assert data.shape==(ny,nx)
            yy,xx=np.mgrid[-h:h+1,start:end]
            x,y=np.moveaxis(project(w,sky(q,xx,yy)),-1,0)
            margin=np.minimum.reduce([x,y,nx-1-x,ny-1-y])
            section=np.s_[:,start-left:end-left]
            take=(margin>6)&(margin>edge[section])
            if not take.any():continue
            val=map_coordinates(np.nan_to_num(data),[y[take],x[take]],order=3)
            im[section][take]=val
            edge[section][take]=margin[take]
            chip[section][take]=b['CCDNUM']
            meta.append((b['CCDNUM'],digest,hex(total),start,end,take.sum()))
            print('sampled',b['CCDNUM'],start,end,take.sum(),flush=True)
        assert f.count==length and len(track)>=58 and not f.read(1)
        print('target detector',max(track,key=lambda a:a[3]),flush=True)
    assert f.md5.hexdigest()==key and len(meta)>0
    print('verified',r.expnum,f.count,'covered',(chip>0).mean(),flush=True)
    tmp=path.with_suffix('.part')
    with tmp.open('wb') as u:
        np.savez_compressed(u,q=q,scale=scale,left=left,h=h,mid=r.mid,expnum=r.expnum,fwhm=r.fwhm if np.isfinite(r.fwhm) else 1.15,
            im=im,chip=chip,track=np.asarray(track),edge=np.clip(edge,0,255).astype(np.uint8),meta=np.asarray(meta),
            md5=key,sha256=f.sha.hexdigest(),count=f.count)
    with np.load(tmp,allow_pickle=False) as a:assert np.array_equal(a['im'],im,equal_nan=True)
    tmp.replace(path)
def run(numbers):
    home.mkdir(parents=True,exist_ok=True)
    d=pd.read_csv(p/'all_visits.csv')
    s=pd.read_csv(p/'constrained.csv')
    grid=frame(s[s.delta<14])
    pos=lonlat(grid[0][2])
    print('center',pos,'extent',grid[1:],flush=True)
    d['ra0'],d['dec0']=pos
    for k in numbers:
        if (ROOT/'halt').exists() or (home/'stop').exists():break
        r=next(r for r in d.itertuples() if r.expnum==k)
        process(r,grid)
        if k!=numbers[-1]:time.sleep(175)
if __name__=='__main__':run([int(n) for n in sys.argv[1:]])
