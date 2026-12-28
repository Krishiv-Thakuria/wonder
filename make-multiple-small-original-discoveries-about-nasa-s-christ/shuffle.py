"""How exceptional are multi-season shifts under a short-memory null?

The null exchanges *paired g,r block medians within a star*. It is deliberately
distinct from the discovery ranking. It includes searches over eligible stars,
time boundaries, and direction of change. Long-term astrophysical autocorrelation
can violate exchangeability. This is not a test for a specific physical cause.
"""
import argparse
import numpy as np
import pandas as pd
from common import OUT
from seasons import EDGES, YEARS, sample, rank


def blocks(h,a,days):
    # Keep only seasons and object IDs passing the same coverage requirements.
    good = h.merge(a[["year","objectid"]], on=["year","objectid"], validate="many_to_one")
    good["block"] = np.floor((good.t-EDGES[good.year.to_numpy()-2018])/days).astype(int)
    z = good.groupby(["seq","year","block","filterid"]).mag.median().unstack().dropna()
    return z[[1,2]].sort_index()


def design(table, minimum):
    count = table.groupby("year").size().reindex(YEARS,fill_value=0).to_numpy()
    edges = np.r_[0,np.cumsum(count)]
    splits = [j for j in range(2,len(YEARS)-1) if min(count[j-2:j+2])>=minimum]
    if not splits:
        return [],[]
    # A year with too few pairs is not used as a donor either.
    valid = {i for j in splits for i in range(j-2,j+2)}
    fields = [np.arange(edges[i],edges[i+1]) if i in valid else np.array([],int)
              for i in range(len(YEARS))]
    return fields,splits


def statistic(mags,fields,splits,rand=None):
    # Compute a median for each season for the actual or randomly reassigned blocks.
    input_indices = np.concatenate(fields)
    vals = mags[input_indices]
    if rand is None:
        order = np.arange(len(input_indices))[None,:]
    else:
        rng,n = rand
        order = rng.random((n,len(input_indices))).argsort(axis=1)
    meds = {}
    start = 0
    for i,field in enumerate(fields):
        n = len(field)
        if n:
            meds[i] = np.median(vals[order[:,start:start+n]],axis=1)
            start += n
    best = np.full(len(order),-np.inf)
    picks = np.zeros(len(order),int)
    for j in splits:
        # Both bands must change in the same direction, in both later seasons.
        for sign in [1,-1]:
            early = np.maximum(sign*meds[j-2],sign*meds[j-1])
            late = np.minimum(sign*meds[j],sign*meds[j+1])
            gap = np.min(late-early,axis=1)
            use = gap > best
            best[use] = gap[use]
            picks[use] = sign*YEARS[j]
    return best,picks


def run(table,days,trials,minimum):
    rows = []
    family_max = np.full(trials,-np.inf)
    for seq, g in table.groupby("seq"):
        fields,splits = design(g,minimum)
        if not splits:
            continue
        mags = g.to_numpy()
        result,split = statistic(mags,fields,splits)
        obs = result[0]
        rng = np.random.default_rng([2264,int(seq),int(days)])
        exceed = 0
        for b in range(0,trials,2000):
            n = min(2000,trials-b)
            sim,_ = statistic(mags,fields,splits,(rng,n))
            family_max[b:b+n] = np.maximum(family_max[b:b+n],sim)
            exceed += np.sum(sim>=obs-1e-9)
        rows.append(dict(seq=seq,block_days=days,eligible=len(splits),signed_split=split[0],
                         gap=obs,exceed=exceed,trials=trials,tail=(exceed+1)/(trials+1)))
        if len(rows)%50==0:
            print(days,len(rows),"objects simulated",flush=True)
    df = pd.DataFrame(rows).sort_values("gap",ascending=False)
    df["tested"] = len(df)
    df["family_exceed"] = [np.sum(family_max>=s-1e-9) for s in df.gap]
    df["family_tail"] = (df.family_exceed+1)/(trials+1)
    return df


def main(trials,days):
    h,a = sample()
    scores = rank(a)
    for width in days:
        z = blocks(h,a,width)
        table = z[z.index.get_level_values("seq").isin(scores.seq)]
        df = run(table,width,trials,minimum=3 if width<=35 else 2)
        print(df.head(10).round(5).to_string(index=False),flush=True)
        df.to_csv(OUT/f"shuffle{width}.csv",index=False,float_format="%.7f")


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--trials",type=int,default=50000)
    parser.add_argument("--days",type=int,nargs="+",default=[30,60,15])
    args=parser.parse_args()
    main(args.trials,args.days)
