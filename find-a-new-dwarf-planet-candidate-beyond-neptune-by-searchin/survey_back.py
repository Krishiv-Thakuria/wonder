"""Take independent three-visit orbital hypotheses back to DECam epochs."""
from pathlib import Path
import argparse,subprocess,time,json,os
import numpy as np,pandas as pd
from sky import DATA,vec,observer,daily_earth,dtype
from survey_api import ROOT
from survey_fields import exposures
from all_fourth import build
from season_fifth import pool
from survey_match import prepare

# Use separate indices for each successive expansion of the footprint.
block=os.getenv('SURVEY_BLOCK','first')
indices={'first':('reverse',0,49),'second':('reverse2',49,78),'third':('reverse3',78,110)}
name,first,default_stop=indices[block]
folder=ROOT/name
survey_type=np.dtype([(name,'S20' if name=='name' else typ) for name,typ in dtype.descr])


def batches(stop):
    e=exposures().sort_values('mjd').reset_index(drop=True)
    for tile in range(first,stop):
        if tile in (28,56):continue
        if tile==4:
            src=ROOT/'dense/0004.csv.gz'
            if not src.exists():src=ROOT/'fields/0004.csv.gz'
            if not src.exists():raise FileNotFoundError(src)
            # The dense footprint needs only its wide sample here.
            for q in pd.read_csv(src,chunksize=100000):yield tile,prepare(q,e,wide=True)
        else:
            yield tile,pool(tile,e)


def create(stop):
    folder.mkdir(exist_ok=True,parents=True)
    path=folder/'survey.bin'
    count=0
    info={}
    with (folder/'survey.tmp').open('wb') as fp,(folder/'obs.tmp').open('wb') as obs:
        np.array([0],dtype='u8').tofile(fp)
        daily_earth()(np.arange(48006.,61500.,12.)+.0008).tofile(fp)
        for i,d in batches(stop):
            d=d[d.mjd.between(55900.,59000.)]
            if not len(d):continue
            t,k=np.unique(d.mjd.values,return_inverse=True)
            v=vec(d.ra,d.dec)
            o=observer(t,'W84')
            np.column_stack([v,o[k],d.mjd.values]).astype('f8').tofile(fp)
            b=np.zeros(len(d),dtype=survey_type)
            for j in ('ra','dec','mjd'):b[j]=d[j]
            b['mag']=d.V
            b['code']=b'W84'
            b['band']=b'V'
            assert max(d.id.str.len())<=20
            b['name']=d.id.values.astype('S20')
            b['line']=d.expnum.values
            b.tofile(obs)
            count+=len(d)
            info[i]=info.get(i,0)+len(d)
            if i%10==0:print(i,'rows',count,flush=True)
        fp.seek(0)
        np.array([count],dtype='u8').tofile(fp)
    (folder/'survey.tmp').replace(path)
    (folder/'obs.tmp').replace(folder/'obs.bin')
    (folder/'info.json').write_text(json.dumps(dict(stop=stop,total=count,tiles=info)))
    print('indexed',count,'positions across',len(info),'tiles including overlaps',flush=True)


def scan(tag,exe,arcsec):
    path=folder/(tag+'.csv')
    if path.exists():return
    b=DATA/tag/'seeds.bin'
    if not b.exists():b=build(tag)
    assert b.stat().st_size%80==0
    print('start',tag,b.stat().st_size//80,flush=True)
    start=time.time()
    tmp=path.with_suffix('.tmp')
    subprocess.run([str(exe),str(folder/'survey.bin'),str(b),str(tmp),str(arcsec),'both'],check=True)
    tmp.replace(path)
    d=pd.read_csv(path)
    print('done',tag,len(d),'hits',d.seed.nunique(),'seeds',sum(d.sep<1.),'within 1 sec',
          round(time.time()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=default_stop)
    p.add_argument('--arcsec',type=float,default=1.5 if block=="third" else 4.)
    p.add_argument('--tags',nargs='+',default=['sparse','brief','pivot','far','lone','lone_short'])
    a=p.parse_args()
    if not (folder/'info.json').exists():create(a.stop)
    if json.loads((folder/'info.json').read_text())['stop']!=a.stop:raise ValueError('use a fresh folder')
    binary=(folder/'back').resolve()
    subprocess.run(['c++','-DSURVEY_WINDOW','-O3','-std=c++17','all_fourth.cpp','-o',str(binary)],check=True)
    for tag in a.tags:
        if (ROOT/'halt').exists():break
        scan(tag,binary,a.arcsec)
