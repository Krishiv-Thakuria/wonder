"""Use the entire shared ZTF–NEOWISE tile to put the Mon-935 comparison in context."""
from itertools import permutations
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from scipy.stats import rankdata

from common import DATA, OUT, members, get
from tile import xyz
from seasons import rank, sample
from irdata import COLS
from colors import quality, visits, near, test
from blink import write_csv

BASE="https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/catalogs/p1bs_psd/healpix_k5/"
YEARS=list(range(5,12))
SEQ=5360


def partition(year):
    part=f"year{year}"
    key=f"{part}/neowiser-healpix_k5-{part}.parquet/healpix_k0=5/healpix_k5=5909/part0.snappy.parquet"
    return get(f"neotile_{part}_part0.snappy.parquet",BASE+key,b"PAR1",pause=7)


def crossmatch(year):
    cache=DATA/f"neo_match_{year}.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    m=members()
    tree=cKDTree(xyz(m.ra,m.dec))
    table=pq.ParquetFile(partition(year))
    rows=[]
    for b in table.iter_batches(batch_size=50000,columns=COLS.split(",")):
        v=b.to_pandas()
        v=v[(v.mjd>58300)&(v.mjd<60490)]
        if not len(v):
            continue
        sep,idx=tree.query(xyz(v.ra,v.dec),distance_upper_bound=1.01/206265.)
        k=np.isfinite(sep)
        rows.append(v[k].assign(seq=m.index.values[idx[k]],dist=sep[k]*206264.80625))
    result=pd.concat(rows,ignore_index=True)
    print(year,"records",table.metadata.num_rows,"within 1.01 arcsec",len(result),flush=True)
    result.to_parquet(cache,index=False)
    return result


def w2only(d):
    valid=(d.dist<1)&(d.cc_flags.str[1]=="0")&(d.moon_masked.str[1]=="0")&(d.qual_frame>0)
    valid &= (d.qi_fact>=.5)&(d.saa_sep>5)&(d.nb==1)&(d.na==0)&(d.w2snr>=10)&(d.w2rchi2<4)
    return d[valid].copy()


def metric(d):
    # The minimum of two opposite absolute changes (mag) for the same annual half.
    # Shorter lists can still provide a paired 2019 vs 2021 estimate.
    row={}
    key=d.set_index(["y","half"])
    if (2019,"fall") in key.index and (2021,"fall") in key.index:
        delta=key.loc[(2021,"fall"),["r","w2"]]-key.loc[(2019,"fall"),["r","w2"]]
        row.update(red_oct=delta.r,ir_oct=delta.w2,oct_gap=min(delta.r,-delta.w2))
    return row


def compare(all_data,h,stars):
    output=[]
    for k in stars.index:
        d=all_data[all_data.seq==k]
        if d.empty:
            continue
        v=visits(k,d)
        t=near(h[h.seq==k],v,28)
        if not t.empty:
            output.append(t[t.nr>=5])
    t=pd.concat(output,ignore_index=True)
    assert not t.duplicated(["seq","y","half"]).any()
    rows=[]
    for k,s in stars.iterrows():
        m=t[t.seq==k].sort_values("mjd")
        rec=dict(seq=k,Mon=s.Mon,n=len(m))
        if len(m)>=2:
            rec.update(metric(m))
        if len(m)>=6:
            rec.update(test(m))
            rec.update(red_span=m.r.max()-m.r.min(),w2_span=m.w2.max()-m.w2.min())
        rows.append(rec)
    return pd.DataFrame(rows),t


def full_search(data):
    # Permute whole October–March pairs with the same mapping at every star.
    # For complete stars, this preserves cross-star instrumental correlations.
    d=data.sort_values(["seq","mjd"])
    use=d[d.groupby("seq").mjd.transform("size")==12]
    assert SEQ in use.seq.values
    assert np.all(use.half.to_numpy().reshape(-1,12)==np.array(["fall","spring"]*6))
    keys=use.seq.unique()
    r=use.r.to_numpy().reshape(-1,12)
    w=use.w2.to_numpy().reshape(-1,12)
    x,y=[rankdata(a,axis=1)-6.5 for a in [r,w]]
    denom=np.sqrt((x*x).sum(1)*(y*y).sum(1))
    moves=np.array(list(permutations(range(6))))
    order=np.arange(12).reshape(6,2)[moves].reshape(-1,12)
    corr=np.einsum("sk,spk->sp",x,y[:,order])/denom[:,None]
    assert np.isfinite(corr).all()
    # Compare all 2 x C(6,2) like-season pairs, always earlier to later.
    i,j=np.triu_indices(12,k=2)
    same=(j-i)%2==0
    i,j=i[same],j[same]
    gap=np.minimum((r[:,j]-r[:,i])[:,None,:],w[:,order[:,i]]-w[:,order[:,j]])
    maxima=np.max(gap,axis=(0,2))
    min_corr=np.min(corr,axis=0)
    max_abs=np.max(abs(corr),axis=0)
    out=[]
    for n,k in enumerate(keys):
        target=corr[n,0]
        best=np.argmax(gap[n,0])
        swing=gap[n,0,best]
        oct_gap=min(r[n,6]-r[n,2],w[n,2]-w[n,6])
        out.append(dict(seq=k,rho=target,n_stars=len(keys),n_perm=len(order),
                        singles_tied_or_lower=int((corr[n]<=target+1e-9).sum()),
                        family_lower=int((min_corr<=target+1e-9).sum()),
                        family_abs=int((max_abs>=abs(target)-1e-9).sum()),
                        peak_gap=swing,earlier=int(i[best]),later=int(j[best]),
                        family_any_pair=int((maxima>=swing-1e-9).sum()),oct_gap=oct_gap,
                        family_vs_oct=int((maxima>=oct_gap-1e-9).sum())))
    return pd.DataFrame(out).sort_values("rho")


def main():
    h,a=sample()
    ids=rank(a).seq.to_numpy()
    stars=members().loc[ids]
    q=pd.concat([crossmatch(i) for i in YEARS],ignore_index=True).sort_values(["seq","mjd"])
    q=q[q.seq.isin(ids)]
    print("Coverage",q.seq.nunique(),len(q))
    for label,fn in [("strict",quality),("w2",w2only)]:
        clean=fn(q)
        stats,t=compare(clean,h,stars)
        family=full_search(t)
        print(label,"counts (0, 2, 6, 12)",[sum(stats.n>=n) for n in (0,2,6,12)])
        print("Paired October dates",stats.oct_gap.count())
        print(stats.nlargest(6,"oct_gap")[["seq","Mon","n","red_oct","ir_oct","rho"]].round(3))
        print(family.head(6).round(3).to_string(index=False))
        write_csv(stats,"population_"+label)
        write_csv(family,"family_"+label)
        write_csv(t[["seq","date","mjd","n_ir","nr","r","w2","r_mad","w2_mad"]],"matched_"+label)
        if label=="strict":
            pilot=pd.read_csv(OUT/"ir_matched.csv")
            check=t.merge(pilot,on=["seq","half","y"],suffixes=("_full","_small"))
            check=check[check.seq==SEQ]
            assert len(check)==12
            for name in ["r","w2","n_ir"]:
                np.testing.assert_allclose(check[name+"_full"],check[name+"_small"],atol=1e-6,rtol=0)


if __name__=="__main__":
    main()
