"""Partition the densest DECam field by its endpoint index, in either direction."""
import ctypes as ct,subprocess,time,json
from pathlib import Path
import numpy as np,pandas as pd
from south_edge import dest,ROOT,exposures,prepare,select,fields,trial,coordinates,keys,solve,follow,match,predictor

folder=dest/'chunk56'


def compiler():
    folder.mkdir(exist_ok=True,parents=True)
    s=Path('ztf_sparse.cpp').read_text()
    s=s.replace('double tol_floor) {','double tol_floor,int start,int stop) {')
    s=s.replace('int aa=0;aa<n;','int aa=start;aa<min(n,stop);')
    s=s.replace('cnt[0]++;','if(abs(a.m-b.m)>1.350001)continue;cnt[0]++;')
    s=s.replace('cnt[2]++;','if(abs(a.m-c.m)>1.350001 || abs(b.m-c.m)>1.350001)continue;cnt[2]++;')
    assert 'int aa=start;' in s and 'int start,int stop' in s
    lib=folder/'chunks.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',lib],
                   check=True,input=s,text=True)
    f=ct.CDLL(str(lib.resolve())).edge_pair
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]+[ct.c_double]*3+[ct.c_int]*2
    f.restype=ct.c_int
    return f


def run():
    f=compiler()
    fp=predictor(folder)
    origin=dict(fields())[56]
    raw=pd.read_csv(ROOT/'fields/0056.csv.gz')
    ex=exposures().sort_values('mjd').reset_index(drop=True)
    d=prepare(raw,ex,wide=True).sort_values(['mjd','ra','id']).dropna(subset=['V']).reset_index(drop=True)
    x=select(d)
    print('raw',len(raw),'eligible',len(d),'selected',len(x),flush=True)
    for j in range(0,len(x),1200):
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        w=folder/f'{j:05d}'
        w.mkdir(exist_ok=True)
        if (w/'stats.json').exists():continue
        stop=min(len(x),j+1200)
        t=time.monotonic()
        z,n=trial(lambda *args:f(*args,j,stop),x,origin[:2],w/'part.tmp',gap=65.,span=1800.,minimum=1.4,projection=coordinates)
        stat=dict(tile=56,start=j,stop=stop,selected=len(x),pair=int(n[1]),quads=int(n[5]),seasons=len(z),colors=0,
                  refined=0,predictions=0,hits=[0]*9,trials=0,passes=0)
        if len(z):
            z=z[np.ptp(x.V.to_numpy()[z[keys].values],axis=1)<=1.35].reset_index(drop=True)
            stat['colors']=len(z)
            a=solve(x,z,origin[:2])
            stat['refined']=len(a)
            print('seeds',j,len(z),len(a),round(time.monotonic()-t,1),flush=True)
            if len(a):
                a[keys]=x.index.to_numpy()[a[keys].values]
                a['ids']=[' '.join(ids) for ids in d.id.to_numpy()[a[keys].values]]
                h,c=match(fp,d,a,origin,w,window=1800.,station='W84')
                stat['predictions']=int(c[1])
                if len(h):follow(d,a,h,w,stat)
        tmp=w/'stats.tmp'
        tmp.write_text(json.dumps(stat,default=lambda x:x.item()))
        tmp.replace(w/'stats.json')
        print('done',j,stat['refined'],stat['predictions'],stat['hits'][0],stat['trials'],
              'passes',stat['passes'],'seconds',round(time.monotonic()-t,1),flush=True)


if __name__=='__main__':run()
