"""Test independent PS1 exposures or NSC catalog positions for the 2006/2016 path."""
import argparse
import time,numpy as np,pandas as pd
from dense_case import dest
from survey_api import nsc,write
from sky import AS,norm,vec
from orbit import Fit
from fink_tests import images


def model():
    x=pd.read_csv(dest/'case.csv')
    s=np.load(dest/'case.npz')
    f=Fit(x.mjd.values,x.code.values,x.ra.values,x.dec.values,.20,
          epoch=float(s['epoch']),limits=(53000,62500))
    f.state,f.cov=s['state'],s['cov']
    return f


def cones(f):
    z=pd.read_csv(dest/'case-extra.csv')
    z=z[(z.off<.88)&(z.sigma<1.7)].copy()
    out=[]
    for day,d in z.groupby(z.mid.astype(int)):
        a,b=d.ra0.mean(),d.dec0.mean()
        radius=(max(AS*norm(vec(a,b)-vec(d.ra0,d.dec0)))+50)/3600
        path=dest/f'check-{day}.csv.gz'
        if not path.exists():
            sql=f"""select ra,dec,mjd,ndet,deltamjd,id,flags,
               least(gmag,rmag,imag,zmag,vrmag) as mag from nsc_dr2.object
               where q3c_radial_query(ra,dec,{a:.7f},{b:.7f},{radius:.7f})"""
            try:
                data=nsc(' '.join(sql.split()),timeout=90)
                if not data.startswith(b'ra,dec,mjd'):raise ValueError('bad table')
                write(path,data)
            except Exception as e:
                print('failed',day,repr(e)[:110],flush=True)
                time.sleep(35)
                continue
            time.sleep(15)
        w=pd.read_csv(path)
        if not len(w):continue
        v=vec(w.ra,w.dec)
        for r in d.itertuples():
            sep=AS*norm(v-vec(r.ra0,r.dec0))
            same=(abs(w.mjd-r.mjd)<.000006)&(w.deltamjd<.005)
            dist=min(sep[same],default=np.inf)
            close=sep.min()
            out.append(dict(day=day,expnum=r.expnum,same=sum(same),off=r.off,sigma=r.sigma,
                            limit=r.Vlim,minAny=close,minSame=dist))
        pd.DataFrame(out).to_csv(dest/'case-nsc.csv',index=False)
        print(day,'visits',len(d),'closest all',round(min(r['minAny'] for r in out if r['day']==day),3),
              'same',round(min(r['minSame'] for r in out if r['day']==day),3),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('kind',choices=['nsc','ps1'])
    args=p.parse_args()
    f=model()
    if args.kind=='nsc':cones(f)
    else:
        folder=dest/'ps1'
        folder.mkdir(exist_ok=True)
        images(f,folder,44)
