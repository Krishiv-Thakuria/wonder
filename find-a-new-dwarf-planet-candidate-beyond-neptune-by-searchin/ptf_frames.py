"""Palomar Transient Factory Level 1 single-exposure source lists at IRSA."""
from ztf_frames import ROOT,write,server,requests,hashlib,time,io,gzip,np,pd,Table,fits
from tess_path import geocentric
from sky import AS,earth,observer,tdb,lonlat,norm,vec
from pathlib import Path
import argparse
folder=ROOT/'ptf'
level='ptf/images/level1/'

def get(link,params):
    key=hashlib.sha256((link+str(params)).encode()).hexdigest()[:24]
    f=folder/(key+'.gz')
    if not f.exists():
        if (ROOT/'halt').exists() or (folder/'stop').exists():raise RuntimeError('paused')
        folder.mkdir(exist_ok=True,parents=True)
        with requests.get(server+link,params=params,timeout=(20,110),stream=True) as h:
            h.raise_for_status()
            raw=h.raw.read(16_000_001,decode_content=True)
            if len(raw)>16e6 or raw.lstrip().startswith(b'<'):raise ValueError(raw[:140])
        write(f,raw)
        time.sleep(11)
    return gzip.open(f,'rb').read()

def meta(ra,dec,width=None,where=None):
    p=dict(POS=f'{ra:.6f},{dec:.6f}')
    if width is not None:p.update(SIZE=width)
    if where:p.update(WHERE=where)
    rows=get('search/'+level.rstrip('/'),p)
    return Table.read(rows.decode().splitlines(),format='ascii.ipac').to_pandas()

def catalog(name):
    assert name.startswith('proc/') and name.endswith('.ctlg') and '..' not in name
    return get('data/'+level+name,{})

if __name__=='__main__':
    a=meta(53.7,7.)
    print(len(a),list(a),flush=True)
    if len(a):
        print(a.iloc[0].to_dict(),flush=True)
        raw=catalog(a.afilename3.dropna().iloc[0])
        with fits.open(io.BytesIO(raw)) as f:
            f.info()
            print(f['OBJECTS'].columns.names,flush=True)
