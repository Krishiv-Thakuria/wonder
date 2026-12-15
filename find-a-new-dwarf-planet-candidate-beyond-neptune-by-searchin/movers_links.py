"""Search all three-date combinations between Sloan moving-source detections."""
from movers_audit import *
from pivot import Pivot,library
from sky import SYSTEM
from ztf_extra import cols
from pathlib import Path


def table(known):
    tag='known' if known else 'slow'
    x=pd.read_csv(folder/(tag+'-checked.csv.gz'),dtype={'objID':str})
    # Row and column velocities in this published catalog are arcsec/hour.
    # Use r as the reference time and the g,r,i measurements for basic quality.
    x=x[x.rmag.between(16.,22.75)&x.e_rmag.between(.002,.23)]
    x=x[(x.gmag-x.rmag).between(-.9,2.3)&(x.rmag-x.imag).between(-.85,1.75)]
    d=x.sort_values(['mjd','id']).reset_index(drop=True)
    d['code']='645'
    d['mag']=d.V
    d['hours']=286.5/3600.
    d['err']=d.e_Vel.fillna(6.).clip(lower=1.35,upper=6.5)
    d['vx']=d.rowV.fillna(0.)
    d['vy']=d.colV.fillna(0.)
    d['vx']=d.vx.where(d.Vel.fillna(0.)<20.,0.)
    d['vy']=d.vy.where(d.Vel.fillna(0.)<20.,0.)
    d['err']=d.err.where(d.Vel.fillna(0.).between(.02,20.),6.)
    d['rmin']=27.
    d['rmax']=400.
    return d


def run(known,gate,maglim):
    d=table(known)
    w=folder/('controls' if known else 'blind')
    w.mkdir(exist_ok=True,parents=True)
    d.to_csv(w/'input.csv.gz',index=False)
    l=Pivot(d,maglim=maglim,gate=gate)
    l.fn=library()
    l.trials=0
    l.buffer=np.empty(100000,dtype='i8')
    print('candidate visits',len(d),flush=True)
    t0=time.monotonic()
    tests=0
    import gzip
    partial=w/'triple.tmp'
    columns=['i','j','k','epoch','loss','sep','H',*cols]
    buf=gzip.open(partial,'wt',compresslevel=3)
    pd.DataFrame(columns=columns).to_csv(buf,index=False)
    hits=0
    names=set()
    batches=[]
    for j in range(len(d)):
        if j%300==0:
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            print('processed',j,'triples',l.trials,'fit',tests,'s',round(time.monotonic()-t0,2),flush=True)
        ids=l.pairs(j,.7)
        a,b=ids[ids<j],ids[ids>j]
        if not len(a) or not len(b):continue
        rows0=list(l.screen(j,a,b))
        if not rows0:continue
        tests+=len(rows0)
        if known:
            for row in rows0:
                if d.Name.iloc[row['i']]==d.Name.iloc[j]==d.Name.iloc[row['k']]:
                    hits+=1
                    names.add(d.Name.iloc[j])
        batches.extend(rows0)
        if len(batches)>=22000:
            pd.DataFrame(batches,columns=columns).to_csv(buf,header=False,index=False)
            batches.clear()
        if tests>1500000:raise ValueError('high density of solutions')
    if batches:pd.DataFrame(batches,columns=columns).to_csv(buf,header=False,index=False)
    buf.close()
    partial.replace(w/'triple.csv.gz')
    print('total',len(d),l.trials,'accepted',tests,'counts',l.counts.tolist(),flush=True)
    if known:print('control matches',hits,'bodies',len(names),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--controls',action='store_true')
    p.add_argument('--gate',type=float,default=3.25)
    p.add_argument('--maglim',type=float,default=6.45)
    a=p.parse_args()
    run(a.controls,a.gate,a.maglim)
