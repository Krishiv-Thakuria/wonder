"""How much light follows a fixed, historically reported rhythm each season?"""
import numpy as np
import pandas as pd
from astropy.time import Time

from common import DATA, OUT, POSITIONS
from blink import write_csv
from ground import visits, sky_patrol
from tile import records

PERIOD={21:3.15,56:5.7957}
OTHER={21:3.1630678,56:5.83}
SEQ={21:5254,56:6801}
STOP=4402.


def add_year(d):
    y=Time(d.t.values+2457000,format="jd").isot
    d["year"]=[int(a[:4])-(a[5:7]<"07") for a in y]
    return d


def patrol(n,limit=.14):
    sky_patrol(n,POSITIONS[n])
    f=pd.read_csv(DATA/f"live{n}sub.csv",comment="#")
    f["t"]=f.bjd-2457000
    f=f[(f.t<STOP)&(f.band=="g")&(f.native_quality==0)&(f.good_image==1)&
        (f.flux_err_mjy>0)&(f.flux_err_mjy<limit)]
    d=visits(f.sort_values("t"))
    assert d.groupby("ref").camera.nunique().max()==1
    return add_year(d)


def ztf(n):
    rec=records()
    rec=rec[(rec.seq==SEQ[n])&(rec.sep<.5)&(rec.filterid<=2)]
    assert len(rec)==2
    for r in rec.itertuples():
        d=pd.DataFrame(dict(t=r.hmjd.astype(float)-56999.5,mag=r.mag.astype(float),
                            flags=r.catflags,err=r.magerr))
        # At Mon-21 every detection has a halo flag. Only use as a secondary check.
        allowed=4096 if n==21 else 0
        d=d[(d["flags"]==allowed)&(d.err>0)&(d.err<.1)&d.mag.between(13.4,20)].copy()
        d=d.groupby(np.floor(d.t+.5))[["t","mag"]].median().reset_index(drop=True)
        d["ref"]="ZTF"
        d["flux"]=3631000.*10.**(-.4*d.mag)
        yield ("g" if r.filterid==1 else "r"),add_year(d)


def design(d,p):
    a=2*np.pi*d.t.to_numpy()/p
    refs=np.unique(d.ref,return_inverse=True)[1]
    b=np.eye(refs.max()+1)[refs]
    return np.column_stack((np.cos(a),np.sin(a),b))


def fit(d,p):
    A=design(d,p)
    y=d.flux.to_numpy()
    coeff,_,rank,_=np.linalg.lstsq(A,y,rcond=None)
    assert rank==A.shape[1]
    pred=A@coeff
    base=A[:,2:]@np.linalg.lstsq(A[:,2:],y,rcond=None)[0]
    power=1-((y-pred)**2).sum()/((y-base)**2).sum()
    return dict(amp=np.linalg.norm(coeff[:2]),power=power,
                phase=np.arctan2(coeff[1],coeff[0])/(2*np.pi),
                cosine=coeff[0],sine=coeff[1])


def wave(t,p,model):
    a=2*np.pi*t/p
    return np.cos(a)*model["cosine"]+np.sin(a)*model["sine"]
