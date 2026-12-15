"""Read ESO VST-ATLAS single-filter source lists."""
from vst_tiles import *
from astropy.io import fits
import gzip

def download(r):
    if not r.dp_id.startswith('ADP.') or not all(c.isalnum() or c in ':-.' for c in r.dp_id):raise ValueError(r.dp_id)
    p=base/(r.dp_id.replace(':','_')+'.fits.gz')
    if not p.exists():
        if (ROOT/'halt').exists() or (base/'stop').exists():raise RuntimeError('paused')
        if sum(t.stat().st_size for t in base.glob('*.fits.gz'))>325000000:raise RuntimeError('cache cap')
        start=time.monotonic()
        url='https://dataportal.eso.org/dataPortal/file/'+r.dp_id
        a=requests.get(url,timeout=(30,260))
        a.raise_for_status()
        if not a.content.startswith(b'SIMPLE  =') or len(a.content)%2880:raise ValueError(a.content[:95])
        with fits.open(io.BytesIO(a.content)) as f:assert len(f)>1
        write(p,a.content)
        print('fetched',r.dp_id,len(a.content),round(time.monotonic()-start,1),flush=True)
        time.sleep(13)
    return gzip.open(p,'rb').read()


def show(i):
    a=survey().loc[i]
    raw=download(a)
    print('sha',hashlib.sha256(raw).hexdigest())
    with fits.open(io.BytesIO(raw)) as f:
        print(len(f),[len(h.data) if h.data is not None else 0 for h in f][:12])
        print('names',f[1].columns.names)
        for j in [0,1]:
            h=f[j].header
            print('meta',j,[(k,h[k]) for k in ['DATE-OBS','MJD-OBS','MJD-END','EXPTIME','PRODCATG','FILTER','MAGZPT','MAGZP','PHOTZP','TEXPTIME','APCOR3','APCOR2','SEEING','FWHM','TEXP','CTYPE1','TCTYP1','REFPUB'] if k in h])
            print('dynamic',[(k,h[k]) for k in h if any(j in k for j in ['ZERO','MAGZ','COMMENT','EXPNO','PHOTZ','APCOR','AMCOR','BRIGHT'])][:15])
        print(str(f[1].data[0])[:540])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('index',type=int,default=7973,nargs='?')
    show(p.parse_args().index)


def collect(indices):
    a=survey()
    failures=0
    for i in indices:
        try:
            d=download(a.loc[i])
            failures=0
            print(i,len(d),hashlib.sha256(d).hexdigest(),flush=True)
        except (ValueError,requests.RequestException) as e:
            print('problem',i,str(e)[:115],flush=True)
            failures+=1
            if getattr(getattr(e,'response',None),'status_code',0) in [401,403,429] or failures==3:break
            time.sleep(21)
