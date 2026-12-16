"""Try an optical stack for the independent 2013 May W84 corridor."""
from decam_maycut import directory
from ps1 import base,requests,pd,np,fits,time,io
from pathlib import Path
from astropy.wcs import WCS
def forecast():
    return pd.read_csv(Path('measurements')/'galactic-check'/'may.csv')
def fetch():
    d=forecast()
    directory.mkdir(parents=True,exist_ok=True)
    center=[d.shortra.mean(),d.shortdec.mean()]
    p=directory/'ps1-r.csv'
    if not p.exists():
        q=requests.get(base+'ps1filenames.py',params=dict(ra=center[0],dec=center[1],filters='r',type='stack'),timeout=120)
        q.raise_for_status()
        b=pd.read_csv(io.StringIO(q.text),sep=r'\s+')
        print(b.head().to_string(index=False),flush=True)
        if not len(b):return
        b.to_csv(p,index=False)
        time.sleep(4)
    for j,r in pd.read_csv(p).head(3).iterrows():
        path=directory/f'ps1-r{j}.fits'
        if not path.exists():
            assert r.filename.startswith('/rings.')
            q=requests.get(base+'fitscut.cgi',params=dict(ra=center[0],dec=center[1],red=r.filename,size=768,format='fits'),timeout=135)
            q.raise_for_status()
            if not q.content.startswith(b'SIMPLE'):raise ValueError(q.content[:100])
            path.write_bytes(q.content)
            time.sleep(4)
        a,h=fits.getdata(path,header=True)
        w=WCS(h,naxis=2)
        x,y=w.all_world2pix([center],0)[0].round().astype(int)
        print(j,a.shape,np.isfinite(a).mean(),np.isfinite(a[y-60:y+60,x-100:x+100]).mean(),np.nanpercentile(a,[5,50,85,99,99.9]),flush=True)
if __name__=='__main__':fetch()
