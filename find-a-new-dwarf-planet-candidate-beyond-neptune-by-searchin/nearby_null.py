"""Split each near-date match by whether a seed reused its label or station."""
from sky import DATA
from experiment import tag
import numpy as np,pandas as pd,glob

def stats(k):
    folder=DATA/tag(k)
    e=pd.read_csv(folder/'extra.csv',dtype={'name':str,'code':str},keep_default_na=False)
    e=e[(e.gap>.55)&(e.gap<30)].copy()
    s=pd.read_csv(folder/'selected.csv',dtype={'name':str,'code':str},keep_default_na=False)
    # Only the three indices are needed. Preserve lexicographic batch order
    # from fourth.load_seeds, including batches with no survivors.
    a=[]
    for p in sorted(folder.glob('batch*.csv')):
        with p.open() as file:
            next(file)
            for line in file:a.append(list(map(int,line.split(',',3)[:3])))
    ids=np.asarray(a)[e.seed.values]
    same=s.name.to_numpy()[ids]==e.name.to_numpy()[:,None]
    station=s.code.to_numpy()[ids]==e.code.to_numpy()[:,None]
    e['label']=np.any(same,axis=1)
    e['both']=np.any(same&station,axis=1)
    e['site']=np.any(station,axis=1)
    # Count distinct unordered pairs between a new label and its
    # closest-in-time seed. Many orbits may share a particular pair.
    near=np.argmin(abs(s.mjd.values[ids]-e.mjd.values[:,None]),axis=1)
    e['partner']=s.name.to_numpy()[ids[np.arange(len(ids)),near]]
    e['partner_site']=s.code.to_numpy()[ids[np.arange(len(ids)),near]]
    pair=set()
    for r in e.itertuples():
        if r.label:continue
        pair.add(tuple(sorted([(r.code,r.name),(r.partner_site,r.partner)])))
    if k==0:e.to_csv(DATA/'nearby-matches.csv',index=False)
    d=e.groupby('seed')[['label','both','site']].any()
    return dict(k=k,total=len(d),same_label=d.label.sum(),same_label_and_site=d.both.sum(),
                different_label=(~d.label).sum(),different_site=(~d.site).sum(),distinct_pairs=len(pair))

if __name__=='__main__':
    out=[]
    for k in range(100):
        if not (DATA/tag(k)/'extra.csv').exists():break
        out.append(stats(k))
    df=pd.DataFrame(out).set_index('k')
    df.to_csv(DATA/'nearby-null.csv')
    t=df.iloc[0]
    control=df.iloc[1:]
    print('n',len(control),pd.DataFrame(dict(sky=t,avg=control.mean(),low=control.min(),high=control.max(),
                                            rank=(1+(control>=t).sum())/len(df))).to_string())
