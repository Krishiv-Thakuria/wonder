"""Pre-2016 Pan-STARRS1 warp coverage and retrieval along a frozen orbit."""
import requests,time,io
import numpy as np,pandas as pd
from astropy.io import fits
from sky import DATA
from orbit import Fit
base='https://ps1images.stsci.edu/cgi-bin/'
def model(which='joint'):
    saved=np.load(DATA/(which+'.npz'))
    f=Fit([60860.],['F51'],[248.],[-14.],.2,epoch=60860.,limits=(54000,63000))
    f.state=saved['state']
    f.cov=saved['cov']
    return f

def footprints(f,folder=DATA):
    path=folder/'ps1.csv'
    if path.exists():return pd.read_csv(path)
    # STScI batch endpoint. One trial coordinate every four days.
    t=np.arange(55000.,57070.,4.)
    co,cov,dist=f.predict(t,'F51')
    src=''.join('%.7f %.7f\n'%(x,y) for x,y in co)
    cache=folder/'ps1-list.txt'
    if not cache.exists() and cache.with_suffix('.txt.gz').exists():
        cache=cache.with_suffix('.txt.gz')
    if not cache.exists():
        r=requests.post(base+'ps1filenames.py',data={'type':'warp','filters':'grizy'},files={'file':('positions.txt',src)},timeout=180)
        r.raise_for_status()
        if not r.text.startswith('projcell'): raise ValueError(r.text[:500])
        cache.write_bytes(r.content)
    all_frames=pd.read_csv(cache,sep=r'\s+')
    if len(all_frames)<1:raise ValueError('empty')
    print('all rows',len(all_frames))
    d=all_frames.drop_duplicates('filename').copy()
    pos,cov,_=f.predict(d.mjd.values,'F51')
    d['pred_ra'],d['pred_dec']=pos.T
    d['sigmax']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    # Confirm each candidate skycell at the actual epoch in one request.
    epochs=d.drop_duplicates('mjd').sort_values('mjd')
    text=''.join('%.7f %.7f\n'%(r.pred_ra,r.pred_dec) for r in epochs.itertuples())
    cache2=folder/'ps1-check.txt'
    if not cache2.exists() and cache2.with_suffix('.txt.gz').exists():
        cache2=cache2.with_suffix('.txt.gz')
    if not cache2.exists():
        time.sleep(3)
        r=requests.post(base+'ps1filenames.py',data={'type':'warp','filters':'grizy'},files={'file':('positions.txt',text)},timeout=180)
        r.raise_for_status()
        cache2.write_bytes(r.content)
    e=pd.read_csv(cache2,sep=r'\s+')
    e=e.merge(d[['filename','pred_ra','pred_dec','sigmax']],on='filename')
    sel=(abs(e.ra-e.pred_ra)<1.e-5)&(abs(e.dec-e.pred_dec)<1.e-5)
    e=e[sel].drop_duplicates('mjd').sort_values('mjd')
    e.to_csv(path,index=False)
    return e

def retrieve(r,size=320,folder=DATA):
    p=folder/r.shortname
    assert p.parent==folder and p.suffix=='.fits' and r.filename.startswith('/rings.')
    if not p.exists():
        resp=requests.get(base+'fitscut.cgi',params={'ra':r.pred_ra,'dec':r.pred_dec,'red':r.filename,'size':size,'format':'fits'},timeout=150)
        resp.raise_for_status()
        if not resp.content.startswith(b'SIMPLE'):raise ValueError(resp.content[:100])
        p.write_bytes(resp.content)
        time.sleep(3)
    return p
if __name__=='__main__':
    fields=footprints(model())
    print(len(fields),fields.groupby('filter').size())
    print(fields[['mjd','filter','pred_ra','pred_dec','sigmax','badflag']].round(5).head(12))
    for r in fields[fields.badflag==0].itertuples():
        try: print(retrieve(r).name,flush=True)
        except Exception as e: print(type(e),str(e)[:150])
