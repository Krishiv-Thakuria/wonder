"""Retrieve selected Sloan corrected frames from SAS for an independent test."""
from stripe_follow import *
from astropy.io import fits
from astropy.wcs import WCS
import bz2,hashlib,warnings


def get(w,r,band):
    run,k,j=int(r.run),int(r.camcol),int(r.field)
    name=f'frame-{band}-{run:06d}-{k}-{j:04d}.fits.bz2'
    p=w/name
    if not p.exists():
        url=f'https://data.sdss.org/sas/dr17/eboss/photoObj/frames/{int(r.rerun)}/{run}/{k}/{name}'
        q=requests.get(url,timeout=(30,160))
        q.raise_for_status()
        if not q.content.startswith(b'BZh') or len(q.content)>15000000:raise ValueError('bad frame')
        if not bz2.decompress(q.content).startswith(b'SIMPLE'):raise ValueError('bad FITS')
        p.write_bytes(q.content)
        time.sleep(10)
    with fits.open(p,memmap=False) as h,warnings.catch_warnings():
        warnings.simplefilter('ignore')
        a=h[0]
        assert int(a.header['RUN'])==run
        return a.data.copy(),WCS(a.header,naxis=2),a.header.copy(),hashlib.sha256(p.read_bytes()).hexdigest()


def selected(i,k):
    w=out/f'{i:03d}'
    pair=pd.read_csv(w/'pairs.csv').iloc[k]
    d=pd.read_csv(w/'sources.csv')
    d=d[d.id.isin([pair['first'],pair['last']])].copy()
    v=views(d)
    g=pd.concat([pd.read_csv(w/f'fields-{k}.csv')[['run','ra','dec']],d[['run','ra','dec']]])
    rows=[]
    for a in g.itertuples():
        h=v[v.run==a.run].copy()
        h['dra']=(h.ra-a.ra)*3600*np.cos(np.deg2rad(a.dec))
        h['ddec']=(h.dec-a.dec)*3600
        r=h.loc[np.hypot(h.dra,h.ddec).idxmin()].copy()
        if abs(r.dra)>315 or abs(r.ddec)>397:continue
        r['ra'],r['dec']=a.ra,a.dec
        r['initial']=int(a.run in d.run.values)
        rows.append(r)
    return pd.DataFrame(rows).sort_values(['quality','initial','run'],ascending=[False,False,True])


def run(i,k,bands,runs=None):
    w=out/f'{i:03d}'
    d=selected(i,k)
    d.to_csv(w/f'frames-{k}.csv',index=False)
    if runs:d=d[d.run.isin(runs)]
    for band in bands:
        for r in d.itertuples():
            if (ROOT/'halt').exists() or (folder/'stop-frames').exists():return
            try:
                im,sky,head,digest=get(w,r,band)
                x,y=sky.all_world2pix(r.ra,r.dec,0)
                print(band,int(r.run),round(float(x),3),round(float(y),3),im.shape,digest,flush=True)
            except Exception as e:
                print('error',int(r.run),repr(e)[:100],flush=True)
                if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(20)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('pair',type=int)
    p.add_argument('--bands',default='rig')
    p.add_argument('--runs',nargs='+',type=int)
    a=p.parse_args()
    run(a.tile,a.pair,a.bands,a.runs)
