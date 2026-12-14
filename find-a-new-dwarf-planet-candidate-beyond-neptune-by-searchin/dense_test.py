"""Check the 8-position dense field hypothesis on deep exposures from other dates."""
import argparse,time
import pandas as pd,numpy as np
from dense_case import dest
from legacy import request,frames,score
from survey_api import ROOT
from sky import vec,norm,AS
from scipy.spatial import cKDTree


def targets():
    d=pd.read_csv(dest/'case-extra.csv')
    # Prioritize unused dates with deep center coverage and low prediction error.
    d=d[(d.off<.83)&(d.sigma<1.7)].copy()
    d['rank']=d.sigma+.5*d.off-.35*(d.Vlim-23)
    d=d.sort_values('rank')
    return d.loc[~d.mid.astype(int).duplicated()].copy()


def pixels(n):
    out=[]
    for r in targets().head(n).itertuples():
        if (ROOT/'halt').exists():break
        try:
            path=request('dense-'+str(r.expnum),r.ra0,r.dec0,size=120)
            live=False
            for frame in frames(path):
                meas=score(frame,[r.ra0,r.dec0])
                if meas is None:continue
                target=meas['exp']==r.expnum
                out.append(dict(pred_exp=r.expnum,target=target,**meas))
                if target:
                    print('exp',r.expnum,r.filter,'sn',round(meas['sn'],3),
                          'limit',round(meas['cal']-2.5*np.log10(5*meas['err']),3),
                          'sigma',round(r.sigma,3),flush=True)
                    live=True
            if not live:print('missing',r.expnum,flush=True)
            if out:pd.DataFrame(out).to_csv(dest/'case-photos.csv',index=False)
        except Exception as e:
            print('failed',r.expnum,repr(e)[:80],flush=True)
            time.sleep(12)


def companions():
    d=pd.read_csv(dest/'case.csv')
    a=pd.read_csv(dest/'all.csv.gz')
    tree=cKDTree(vec(a.ra,a.dec))
    for x in d[d.code=='W84'].itertuples():
        near=a.iloc[tree.query_ball_point(vec(x.ra,x.dec),80/AS)].copy()
        near=near[(abs(near.mjd-x.mjd)<.25)&(near.mjd!=x.mjd)]
        if not len(near):continue
        near['sep']=AS*norm(vec(near.ra,near.dec)-vec(x.ra,x.dec))
        near['rate']=near.sep/(24*abs(near.mjd-x.mjd))
        z=near[(near.rate<100)&(abs(near.V-x.V)<1.5)]
        print(x.id,len(z),'possible motions',flush=True)
        if len(z):print(z[['id','expnum','sep','rate','V']].sort_values('sep').head(6).round(3).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=8)
    args=p.parse_args()
    if (dest/'all.csv.gz').exists():companions()
    pixels(args.limit)
