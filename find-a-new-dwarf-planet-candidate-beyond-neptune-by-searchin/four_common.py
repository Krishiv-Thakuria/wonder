"""Test several independently fitted tracks in the same DECam image."""
from four_mixed import *
from decam_measure import measure
from plane_chips import find_archive
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from types import SimpleNamespace
import hashlib,requests,subprocess,os,warnings
from four_chip import prepare as freeze_chip
def schedule(group=45,cap=8950):
    w=folder(cap)/f'{group:03d}'
    a=pd.read_csv(w/'check.csv')
    b=pd.read_csv(w/'members.csv')
    selections=[]
    for r in a[a.p>.05].itertuples(index=False):
        d=b[b.ref==r.ref].copy()
        g=fit(d,pd.Series(r._asdict()))
        h=plan(d,g,r.ref)
        selections.append(h.assign(ref=r.ref,hold=r.hold))
    v=pd.concat(selections,ignore_index=True)
    v['strong']=(v.hold<1.)
    daily=v.groupby('expnum').agg(n=('ref','size'),best=('strong','sum'),score=('score','mean'),maxsep=('sep','max'),sigma=('sigma','max'),f=('filter','first'),sec=('exptime','first'))
    daily['quality']=daily.score-.75*daily.maxsep
    z=daily.sort_values(['best','n','quality'],ascending=False)
    print(z.head(6).round(3).to_string())
    v.to_csv(w/'common.csv',index=False)
    return w,v,z
def retrieve(w,q):
    target=w/(q.id+'.all')
    if target.exists():return target
    tmp=w/(q.id+'.partial')
    base=os.environ.get('BASE','.')
    current=1024*int(subprocess.check_output(['du','-sk',base]).split()[0])
    if current>18_485_000_000 or (ROOT/'halt').exists():raise RuntimeError('workspace check')
    with requests.get('https://astroarchive.noirlab.edu/api/retrieve/'+q.md5sum,stream=True,timeout=(25,600)) as response:
        response.raise_for_status()
        size=int(response.headers['Content-Length'])
        if size>600000000:raise ValueError(size)
        print(time.ctime(),q.id,'size',size,flush=True)
        with tmp.open('wb') as out:
            for data in response.iter_content(262144):out.write(data)
        if tmp.stat().st_size!=size:raise ValueError('length')
    with tmp.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==q.md5sum
    tmp.rename(target)
    return target
def take(w,v,n):
    part=v[v.expnum==n].copy()
    assert len(part)
    q=find_archive(w,next(part.itertuples()))
    if q is None:return
    target=retrieve(w,q)
    if n==601765:
        from four_skygrid import extract
        extract(w,n)
    with fits.open(target,memmap=False) as hd:
        for r in part.itertuples():
            y=w/r.ref
            y.mkdir(exist_ok=True)
            raw=y/(q.id+'.target.fits')
            saved=Path(f'measurements/y4-{n}-{r.ref}.npz')
            if saved.exists():continue
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',FITSFixedWarning)
                for h in hd[1:]:
                    if not h.is_image or len(h.shape)!=2:continue
                    proj=WCS(h.header,naxis=2)
                    x,z=proj.all_world2pix([[r.ra0,r.dec0]],0,quiet=True)[0]
                    if min(x,z,h.shape[1]-x,h.shape[0]-z)>30:
                        fits.PrimaryHDU(h.data,header=h.header).writeto(raw,overwrite=True,output_verify='silentfix')
                        print('on chip',r.ref,h.name,round(x),round(z),flush=True)
                        break
                else:
                    print('outside',r.ref,flush=True)
                    (y/f'{n}.miss').write_text('off detector or edge\n')
                    continue
            detail=SimpleNamespace(id=q.id,mjd=r.mid,band=r.filter,exposure=r.exptime,pred_ra=r.ra0,pred_dec=r.dec0,sigmax=r.sigma)
            result=measure(detail,filename=raw)
            pd.DataFrame([result]).to_csv(y/f'pixel-{n}.csv',index=False)
            v[v.ref==r.ref].to_csv(y/'plan.csv',index=False)
            freeze_chip(n,y,'-'+r.ref)
            assert saved.stat().st_size>5000
            raw.unlink()
            time.sleep(11)
    target.unlink()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--group',type=int,default=45)
    p.add_argument('--cap',type=int,default=8950)
    p.add_argument('--exp',type=int)
    a=p.parse_args()
    w,v,z=schedule(a.group,a.cap)
    if a.exp:take(w,v,a.exp)
