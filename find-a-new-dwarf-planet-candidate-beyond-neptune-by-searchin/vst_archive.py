"""Inventory VST single-band source lists and neighboring deep fields at ESO."""
from survey_api import ROOT,write
import argparse,requests,hashlib,time,io
import pandas as pd,numpy as np

base=ROOT/'vst'


def read(sql,service='obs',cap=45000):
    sql=' '.join(sql.split())
    name=hashlib.sha256((service+sql).encode()).hexdigest()[:21]
    p=base/f'{name}.csv.gz'
    if not p.exists():
        if (ROOT/'halt').exists() or (base/'stop').exists():raise RuntimeError('paused')
        base.mkdir(parents=True,exist_ok=True)
        url=f'https://archive.eso.org/tap_{service}/sync'
        r=requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=cap),timeout=(30,200))
        if not r.ok or r.content.lstrip().startswith(b'<'):print(r.status_code,r.content[:500],flush=True)
        r.raise_for_status()
        if r.content.lstrip().startswith(b'<') or len(r.content)>35000000:raise ValueError('check result')
        write(p,r.content)
    d=pd.read_csv(p,low_memory=False)
    d.columns=d.columns.str.lower()
    if len(d)>=cap:raise ValueError('check for truncation')
    return d


def info():
    d=read("SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='ivoa.ObsCore'")
    print('columns',' '.join(d.column_name),flush=True)
    time.sleep(14)
    d=read("SELECT table_name FROM TAP_SCHEMA.tables WHERE table_name LIKE '%ATLAS%' OR table_name LIKE '%VPHAS%' OR table_name LIKE '%VVV%' OR table_name LIKE '%KIDS%' OR table_name LIKE '%KiDS%'","cat")
    print('tables',d.table_name.tolist(),flush=True)


if __name__=='__main__':info()


def inventory(name):
    if name not in ['VST-ATLAS','KIDS','VPHASplus','ADHOC']:raise ValueError(name)
    s=read(f"""SELECT dp_id,s_ra,s_dec,t_min,t_max,t_exptime,filter,s_fov,s_resolution,access_estsize,abmaglim,gal_lat
        FROM ivoa.ObsCore WHERE instrument_name='OMEGACAM' AND dataproduct_subtype='srctbl' AND obs_collection='{name}'""")
    s=s.sort_values('t_min')
    return s.reset_index(drop=True)
