"""Repetition in distinct visits and frequency-ratio checks for two narrow bands."""
import numpy as np
import pandas as pd
from radio_data import OUT, FIG


def pairs(a,width=8):
    x=a.sort_values('rest_hz').reset_index(drop=True)
    v=x.rest_hz.to_numpy()
    stop=np.searchsorted(v,v+width,side='right')
    rows=[]
    for i in np.flatnonzero(stop>np.arange(len(v))+1):
        j=np.arange(i,stop[i])
        scan=x.scan.iloc[j].to_numpy()
        q=len(np.unique(scan))
        if q<2:continue
        rows.append(dict(day=x.day.iloc[i],low_hz=v[i],span_hz=v[stop[i]-1]-v[i],
                   low_obs_mhz=x.hz.iloc[i]/1e6,nscan=q,
                   scans=' '.join(map(str,sorted(set(scan)))),least_snr=x.snr.iloc[j].min(),
                   min_distance=x.other_hz.iloc[j].min()))
    return rows


def side_lines(a):
    # The closest November 27 matches suggested a comb at 12 MHz multiples.
    # Compare fractional shifts at all other multiples in the same scan.
    a=a[a.day==20251127]
    rows=[]
    for m,lo,hi in [(984,-24000,-22500),(888,-19600,-18700)]:
        for s,d in a.groupby('scan'):
            sub=d[(d.hz-1e6*m).between(lo,hi)]
            for r in sub.itertuples():
                harmonic=np.rint(d.hz/r.hz*m/12)
                delta=d.hz-harmonic*(r.hz*12/m)
                drift=d.slope-d.hz/r.hz*r.slope
                q=d[(harmonic!=m/12)&(abs(delta)<6)&(abs(drift)<.03)]
                info=dict(scan=s,mhz=m,utc_mjd=r.mjd,obs_hz=r.hz,rest_hz=r.rest_hz,
                          rate=r.slope,expected=r.expected,snr=r.snr,match=r.match)
                if not len(q):rows.append(info)
                for i,v in q.iterrows():
                    rows.append(dict(**info,other_mhz=int(harmonic.loc[i]*12),other_hz=v.hz,
                                  offset=delta.loc[i],rate_difference=drift.loc[i]))
    z=pd.DataFrame(rows)
    z.to_csv(FIG/'neighbors.csv',index=False,float_format='%.14g')
    return z


def run():
    a=pd.DataFrame(dict(np.load(OUT/'on.npz')))
    b=a[a.match]
    matches=[]
    for day,v in b.groupby('day'):
        for width in [4,8,16,32]:
            rr=pairs(v,width)
            if width==8:matches.extend(rr)
            print(day,width,'multi-visit windows',len(rr),'max scans',max([1]+[r['nscan'] for r in rr]))
    d=pd.DataFrame(matches)
    print(d.round(3).to_string(index=False))
    d['min_distance']=d.min_distance.replace(np.inf,np.nan)
    d.to_csv(FIG/'repeat.csv',index=False,float_format='%.15g')
    z=side_lines(a)
    print(z.groupby('mhz').other_mhz.agg(['count','size']))
    print('cross-day within 80 Hz')
    s=b.sort_values('rest_hz')
    v=s.rest_hz.to_numpy()
    day=s.day.to_numpy()
    q=0
    for i,a2 in enumerate(np.searchsorted(v,v+80,'right')):
        q+=sum(day[i+1:a2]!=day[i])
    print(q)


if __name__=='__main__': run()
