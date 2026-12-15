"""Test multiple independent ephemerides on one checksum-verified InstCal mosaic."""
from reflex_plan import *
from plane_chips import find_archive
from decam import fits,WCS,FITSFixedWarning,warnings
from pixels import mad
from pathlib import Path
from scipy.ndimage import gaussian_filter
import hashlib,os,subprocess
folder=dest/'chips'
def get(r):
    q=find_archive(folder,r)
    if q is None:return
    tmp=folder/(q.id+'.partial')
    def done():
        with tmp.open('rb') as f:return hashlib.file_digest(f,'md5').hexdigest()==q.md5sum
    if tmp.exists() and done():return tmp
    start=tmp.stat().st_size if tmp.exists() else 0
    headers={'Range':f'bytes={start}-'} if start else {}
    with requests.get('https://astroarchive.noirlab.edu/api/retrieve/'+q.md5sum,
                      headers=headers,stream=True,timeout=(28,160)) as response:
        response.raise_for_status()
        if response.status_code==200:start=0
        if start and not response.headers.get('Content-Range','').startswith('bytes '+str(start)+'-'):raise ValueError('invalid range')
        n=int(response.headers['Content-Length'])
        used=int(subprocess.check_output(['du','-sk',os.environ.get('BASE','.')]).split()[0])*1024
        if n>1000e6 or n+used>18.96e9:raise ValueError('capacity')
        print(q.id,'bytes',n,'start',start,flush=True)
        with tmp.open('ab' if start else 'wb') as f:
            for block in response.iter_content(262144):
                if (ROOT/'halt').exists() or (dest/'stop').exists():return
                f.write(block)
    if not done():raise ValueError('checksum')
    return tmp
def cut(k,num):
    folder.mkdir(exist_ok=True)
    original=dest/f'{k:02d}'/'plan.csv'
    p=pd.read_csv(original if original.exists() else Path('measurements')/'mosaics'/f'{k:02d}-{num}-plan.csv')
    a=p[(p.expnum==num)&(p.gap>.55)&(p.sigma<1.5)].copy().reset_index(drop=True)
    if not len(a):raise ValueError('no qualifying predictions')
    a['key']=[f'{k:02d}-{int(j)}-{num}' for j in a.trial]
    path=folder/f'{k:02d}-{num}.npz'
    if path.exists():return path
    print('scheduled',len(a),num,flush=True)
    raw=get(next(a.itertuples()))
    if raw is None:return
    images={}
    table=[]
    with fits.open(raw,memmap=False) as hd:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            for h in hd[1:]:
                if not h.is_image or len(h.shape)!=2:continue
                w=WCS(h.header,naxis=2)
                pix=w.all_world2pix(a[['ra0','dec0']].to_numpy(),0,quiet=True)
                for j,(x,y) in enumerate(pix):
                    if not (30<=x<h.shape[1]-31 and 30<=y<h.shape[0]-31):continue
                    r=a.iloc[j]
                    if r.key in images:continue
                    x0=max(0,round(x)-86)
                    y0=max(0,round(y)-86)
                    images[r.key]=h.data[y0:round(y)+87,x0:round(x)+87].copy()
                    table.append(dict(key=r.key,trial=r.trial,x=x-x0,y=y-y0,chip=h.name,
                            origin_x=x0,origin_y=y0,sigma=r.sigma,ra=r.ra0,dec=r.dec0,filter=r['filter'],
                            fwhm=r.fwhm,margin=r.margin,mid=r.mid))
    if not images:
        print('No predictions fell on valid chip interiors',flush=True)
        raw.unlink()
        return
    np.savez_compressed(path,**images)
    pd.DataFrame(table).to_csv(path.with_suffix('.csv'),index=False)
    with np.load(path) as z:
        for key,val in images.items():assert np.array_equal(z[key],val,equal_nan=True)
    raw.unlink()
    return path
def inspect(path):
    b=pd.read_csv(path.with_suffix('.csv'))
    rows=[]
    with np.load(path) as images:
        for r in b.itertuples():
            im=images[r.key].astype(float)
            sigma=np.clip(r.fwhm/.263/2.355,1.05,3.8)
            good=np.isfinite(im)&(im!=0)
            if good.mean()<.7:continue
            x,y=round(r.x),round(r.y)
            z=np.where(good,im-np.median(im[good]),0)
            c=gaussian_filter(z,sigma)-gaussian_filter(z,4.5*sigma)
            dist=np.hypot(*[v-l for v,l in zip(np.indices(z.shape),[r.y,r.x])])
            ok=good&(dist>14)&(dist<66)
            scale=mad(c[ok])
            if scale<=0 or not np.isfinite(scale):continue
            h=(c-np.median(c[ok]))/scale
            radius=np.clip(2.5*r.sigma,.45,1.5)
            peak=h[dist<radius/.263].max()
            rows.append(dict(key=r.key,center=h[y,x],peak=peak,radius=radius,background=sum(h[ok]>h[y,x])/ok.sum()))
    a=pd.DataFrame(rows)
    print(a.round(3).to_string(index=False),flush=True)
    a.to_csv(path.with_suffix('.scores.csv'),index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('field',type=int)
    p.add_argument('exposure',type=int)
    a=p.parse_args()
    if not (ROOT/'halt').exists() and not (dest/'stop').exists():
        path=cut(a.field,a.exposure)
        if path:inspect(path)
