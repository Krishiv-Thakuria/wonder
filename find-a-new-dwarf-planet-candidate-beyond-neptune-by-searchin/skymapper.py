"""Retrieve selected public SkyMapper DR4 measurements and image metadata."""
import argparse,hashlib,time,gzip
from io import BytesIO
import pandas as pd,numpy as np,requests
from sky import DATA
from ztf_sweep import controls

site='Q55'
root=DATA/'skymapper'
api='https://api.skymapper.nci.org.au/public/tap/sync/'


def file(sql):
    return root/(hashlib.sha256(sql.encode()).hexdigest()[:18]+'.csv.gz')


def get(sql,limit=150000):
    start=time.monotonic()
    root.mkdir(exist_ok=True,parents=True)
    p=file(sql)
    if not p.exists():
        param=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=str(limit))
        with requests.get(api,params=param,stream=True,timeout=(25,200)) as res:
            res.raise_for_status()
            data=bytearray()
            for b in res.iter_content(65536):
                data.extend(b)
                if len(data)>40000000:raise ValueError('response too large')
        if not data.endswith(b'\n') or b'<?xml' in data or b'<html' in data:
            raise ValueError(data[:500])
        n=data.count(b'\n')-1
        if n>=limit or n in [10000,50000,100000]:raise ValueError('check truncation')
        t=p.with_suffix('.tmp')
        t.write_bytes(gzip.compress(bytes(data),compresslevel=3))
        t.replace(p)
        print(p.name,'rows',n,'seconds',round(time.monotonic()-start,2),flush=True)
    return pd.read_csv(p)


def cone(ra,dec,radius,x='raj2000',y='dej2000'):
    return f"1=CONTAINS(POINT('ICRS',{x},{y}),CIRCLE('ICRS',{ra:.5f},{dec:.5f},{radius:.5f}))"


def groups(ra,dec,radius):
    return ('SELECT object_id,raj2000,dej2000,mean_epoch,rms_epoch,ngood,flags,nimaflags,'
            'class_star,mean_fwhm,g_psf,r_psf,i_psf,z_psf,e_g_psf,e_r_psf,e_i_psf,e_z_psf,'
            'gaia_dr3_dist1,ps1_dr1_dist,ls_dr9_dist,nsc_dr2_dist FROM dr4.master WHERE '
            'rms_epoch<0.22 AND flags<4 AND '+cone(ra,dec,radius))
