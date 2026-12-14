"""Collate Rubin-only triples with support on a separate fourth night."""
import numpy as np,pandas as pd,json
from fink_search import ROOT
def enumerate_arcs():
    for path in sorted(ROOT.glob('cone*/profiles.csv')):
        d=pd.read_csv(path)
        if not len(d):continue
        a=pd.read_csv(path.parent/'alerts.csv')
        out={}
        for r in d[d.n_extra>0].itertuples():
            for idx,dist in json.loads(r.extra):
                ids=tuple(sorted((r.i,r.j,r.k,idx)))
                v=a.iloc[list(ids)]
                if np.diff(v.mjd).min()<.43:continue
                if ids not in out:out[ids]={'cone':path.parent.name,'indices':str(ids),
                      'ids':','.join(map(str,v.diaSourceId)),'first':v.mjd.min(),
                      'span':np.ptp(v.mjd),'V':np.median(v.V),'trials':0,'H':r.H,
                      'sep':dist,'worst':dist,'cat':r.match,'offset':r.distance,
                      'ra':r.ra,'dec':r.dec,'range':r.r}
                rec=out[ids]
                rec['sep']=min(rec['sep'],dist)
                rec['worst']=max(rec['worst'],dist)
                rec['trials']+=1
        yield from out.values()
if __name__=='__main__':
    q=pd.DataFrame(enumerate_arcs())
    if len(q):
        q=q.sort_values('sep')
        q.to_csv(ROOT/'quartets.csv',index=False)
        print('four separated nights',len(q))
        print(q.drop(columns=['ids','first']).round(3).head(60).to_string(index=False))
