"""Sloan Solar System Objects from Sergeyev and Carry 2021, VizieR J/A+A/652/A59."""
import numpy as np,pandas as pd
from survey_api import ROOT,write
import requests,io,gzip,time,argparse,hashlib
from astropy.time import Time

folder=ROOT/'movers'
url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
cols='objID,run,camcol,field,RAJ2000,DEJ2000,TAIr,rowV,colV,e_rowV,e_colV,Vel,e_Vel,gmag,rmag,imag,zmag,e_gmag,e_rmag,e_imag,e_zmag,'+','.join('o'+c+b for b in 'riuzg' for c in ['RA','DE'])+',Name,DynClass,Heliodist,boffset,bknown,R2'


def query(rules,maximum=100000,keys=cols):
    param={'-source':'J/A+A/652/A59/sso','-out.max':str(maximum),'-out':keys,'-oc.form':'d',**rules}
    p=folder/(hashlib.sha256(str(param).encode()).hexdigest()[:18]+'.tsv.gz')
    if not p.exists():
        if (ROOT/'halt').exists() or (folder/'stop').exists():raise RuntimeError('paused')
        with requests.get(url,params=param,stream=True,timeout=(20,255)) as r:
            r.raise_for_status()
            a=bytearray()
            for part in r.iter_content(131072):
                a.extend(part)
                if len(a)>65000000:raise ValueError('oversized response')
        if b'#Column' not in a or b'#ERROR' in a:raise ValueError(bytes(a[-420:]))
        write(p,a)
    x=gzip.decompress(p.read_bytes()).decode()
    rows=[l for l in x.splitlines() if l.strip() and not l.startswith('#')]
    print('count',max(0,len(rows)-3),'file',p.name,flush=True)
    if not rows:return pd.DataFrame(columns=keys.split(','))
    if len(rows)-3>=maximum:raise ValueError('limit reached')
    h=[s.strip() for s in rows[0].split('\t')]
    print('units',dict(zip(h,rows[1].split('\t'))),flush=True)
    d=pd.read_csv(io.StringIO('\n'.join(rows[3:])),sep='\t',names=h,skipinitialspace=True,dtype={'objID':str})
    for key in keys.split(','):
        if key in ['objID','Name','DynClass']:d[key]=d[key].astype('string').str.strip()
        else:d[key]=pd.to_numeric(d[key],errors='coerce')
    return d


def slow():
    d=query({'Vel':'0.0..8.5','bknown':'0','rmag':'15..22.75'})
    print('slow',len(d),flush=True)
    if len(d):
        print(d[['TAIr','RAJ2000','DEJ2000','Vel','rowV','colV','rmag','boffset','bknown']].head(4).to_string(index=False))
        print(d.Vel.describe(),d.groupby('boffset').size().to_dict())
        d.to_csv(folder/'slow.csv.gz',index=False)


def controls():
    q=query({'Heliodist':'>=25','rmag':'15..23.0'},maximum=12000)
    print('controls',len(q),'unique',q.Name.nunique(),'speeds',q.Vel.quantile([.1,.5,.9]).values,flush=True)
    q.to_csv(folder/'known.csv.gz',index=False)


if __name__=='__main__':
    slow()
    time.sleep(20)
    controls()
