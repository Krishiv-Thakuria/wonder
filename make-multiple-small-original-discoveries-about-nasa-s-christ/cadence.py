"""Injection/recovery and same-detector checks on seasonal coherent variability."""
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import rankdata
from common import DATA, OUT, POSITIONS, get
from exposures import BASE
from astropy.table import Table
from urllib.parse import urlencode
from modulation import PERIOD, design, fit, wave, patrol, ztf
from tile import TILE,match
from blink import write_csv

CASES=[(21,2019,2023),(56,2022,2020)]
DRAWS=20000


def simulate(d,p,amplitude,rng,days,trial):
    # Hold timestamps and reference IDs fixed. Use observed residuals after
    # fitting weak-season sine, cosine and reference offsets.
    A=design(d,p)
    B=np.linalg.pinv(A)
    y=d.flux.to_numpy()
    noise=y-A@(B@y)
    block=np.floor(d.t.to_numpy()/days)
    groups=np.unique(block,return_inverse=True)[1]
    signs=rng.choice([-1.,1.],size=(groups.max()+1,DRAWS))
    err=B[:2]@(noise[:,None]*signs[groups])
    phi=rng.uniform(-np.pi,np.pi,size=DRAWS)
    phase=np.array([np.cos(phi),np.sin(phi)])
    if trial==p:
        projected=phase
    else:
        projected=(B[:2]@design(d,trial)[:,:2])@phase
    recovered=np.linalg.norm(amplitude*projected+err,axis=0)
    return np.percentile(recovered,[2.5,50,97.5])


def injections():
    rows=[]
    for n,strong,weak in CASES:
        v=patrol(n)
        s=v[v.year==strong]
        w=v[v.year==weak]
        p=PERIOD[n]
        high=fit(s,p)["amp"]
        low=fit(w,p)["amp"]
        rng=np.random.default_rng(391231+n)
        for days in [3,7,14,28]:
            for trial in [p,.99*p,1.01*p]:
                q=simulate(w,p,high,rng,days,trial)
                rows.append(dict(Mon=n,source_year=strong,test_year=weak,days=days,
                                 tested_period=p,injected_period=trial,injected_amp=high,
                                 weak_amp=low,q025=q[0],q50=q[1],q975=q[2]))
    return write_csv(rows,"recovery")


def comparison_sample():
    # Read the same tile in batches. Use all g objects on the two target channels.
    cache=DATA/"same_channel.parquet"
    if not cache.exists():
        match()
        pieces=[]
        for batch in pq.ParquetFile(TILE).iter_batches(batch_size=8192):
            a=pa.Table.from_batches([batch]).flatten()
            use=(a["filterid"].to_numpy()==1)&(
                ((a["fieldid"].to_numpy()==513)&(a["rcid"].to_numpy()==22))|
                ((a["fieldid"].to_numpy()==1507)&(a["rcid"].to_numpy()==33)))
            if use.any():
                pieces.append(a.filter(pa.array(use)))
        a=pa.concat_tables(pieces)
        pq.write_table(a.rename_columns([s.split(".")[-1] for s in a.column_names]),cache)
    return pq.read_table(cache).to_pandas()


def template_rank(x,pred):
    y=rankdata(x,axis=1)
    y-=y.mean(axis=1,keepdims=True)
    z=rankdata(pred)
    z-=z.mean()
    return (y@z)/(np.linalg.norm(z)*np.linalg.norm(y,axis=1))


def quality56():
    ra,dec=POSITIONS[56]
    url=BASE+"search/ztf/products/sci?"+urlencode({"POS":f"{ra},{dec}"})
    f=get("metamon56",url,b"\\",pause=8)
    d=Table.read(f,format="ascii.ipac").to_pandas()
    return d[(d.field==1507)&(d.fid==1)&(d.rcid==33)].copy()


def controls():
    quality=quality56()
    refs=comparison_sample()
    rows=[]
    table=[]
    for n,strong,weak in CASES:
        ra,dec=POSITIONS[n]
        v=patrol(n)
        q=refs[refs.rcid==(22 if n==21 else 33)].copy()
        q["sep"]=60*np.hypot((q.objra-ra)*np.cos(np.deg2rad(dec)),q.objdec-dec)
        q=q[(q.sep>.5)&(q.sep<25)].sort_values(["sep","objectid"])
        g=dict(ztf(n))["g"]
        for year in [strong,weak]:
            data=g[g.year==year].copy()
            target=data.mag.values
            time=data.t.values
            model=fit(v[v.year==year],PERIOD[n])
            pred=wave(time,PERIOD[n],model)
            rows_n=[]
            # Control at exactly the same nights, clean source flags and comparable magnitude.
            for r in q.itertuples():
                ok=(r.catflags==0)&(r.magerr>0)&(r.magerr<.1)
                if ok.sum()<len(data):
                    continue
                if abs(np.median(r.mag[ok])-np.median(target))>1:
                    continue
                t=r.hmjd[ok]-56999.5
                mag=r.mag[ok]
                same=np.abs(t[:,None]-time[None,:])<.15
                if not same.any(axis=0).all():
                    continue
                row=np.nanmedian(np.where(same,mag[:,None],np.nan),axis=0)
                if abs(np.median(row)-np.median(target))<=.75:
                    rows_n.append(row)
                if len(rows_n)>=250:
                    break
            X=np.array(rows_n)
            assert len(X)>=20
            # A positive delta means the field is fainter than typical.
            offset=np.median(X-np.median(X,axis=1,keepdims=True),axis=0)
            target_resid=target-offset
            rho=template_rank(-target_resid[None,:],pred)[0]
            control_rho=template_rank(-X+offset,pred)
            amp=np.ptp(target_resid)
            c_amp=np.ptp(X-offset,axis=1)
            rows.append(dict(Mon=n,year=year,n=len(data),controls=len(X),
                             max_abs_offset=np.abs(offset).max(),rho=rho,
                             rho_raw=template_rank(-target[None,:],pred)[0],
                             as_high_rho=(control_rho>=rho).sum(),ptp_mag=amp,
                             as_wide_ptp=(c_amp>=amp).sum(),
                             as_high_both=((c_amp>=amp)&(control_rho>=rho)).sum()))
            for i,t in enumerate(time):
                meta={}
                if n==56:
                    images=quality[(quality.obsjd-2457000-t).abs()<.15]
                    assert len(images)>=1
                    meta=dict(frames=len(images),image_bits=int(np.bitwise_or.reduce(images.infobits)))
                table.append(dict(Mon=n,year=year,t=t,mag=target[i],pred_mjy=pred[i],**meta,
                                  offset=offset[i],corrected_mag=target_resid[i]))
    write_csv(table,"matched_dates")
    return write_csv(rows,"matched_fields")


if __name__=="__main__":
    print(injections().query("days==7").round(4).to_string(index=False))
    print(controls().round(4).to_string(index=False))
