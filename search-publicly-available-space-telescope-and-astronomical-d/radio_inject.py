"""Positive/negative checks on the catalog filters, conditional on a reported hit."""
import numpy as np
import pandas as pd
from radio_search import FIG, LIGHT, load_hits, score
from radio_null import peak_span


def run():
    survey=pd.read_csv(FIG/'scans.csv')
    obs=survey[survey.month=='2025_11'].set_index('scan',drop=False)
    scenarios=['moving','reversed','shared']
    # Place simulated hits in several well-separated November 18 scans.
    # Keep a fixed set of rest frequencies across scans, including gaps.
    rng=np.random.default_rng(27112025)
    n=2000
    f0=rng.uniform(865.e6,1025.e6,n)
    rows=[]
    for j,b,_ in load_hits('2025_11'):
        if j not in (3,6,7,10):continue
        r=obs.loc[j]
        nonzero=b.step!=0
        grid=np.median(b.slope[nonzero]/b.step[nonzero])
        channel=r.df*1e6
        # Construct a line from the range rate at the start and end,
        # rounding frequency and slope onto their respective grids.
        start=f0*(1-r.rv_ms/LIGHT)
        end=f0*(1-(r.rv_ms+r.accel*r.duration)/LIGHT)
        f=856.e6+np.rint((start-856.e6)/channel)*channel
        steps=np.rint((end-start)/(grid*r.duration)).astype(int)
        mock=pd.DataFrame(dict(hz=f,step=steps,slope=steps*grid,beam=0,mjd=r.mjd,snr=20.))
        for label in scenarios:
            add=mock
            if label=='reversed':add=mock.assign(step=-steps,slope=-steps*grid)
            if label=='shared':add=pd.concat([mock,mock.assign(beam=1)])
            t=score(pd.concat([b,add],ignore_index=True),r).tail(n)
            assert np.array_equal(t.hz,f)
            for k,hit in enumerate(t.itertuples()):
                rows.append((label,j,k,hit.rest_hz,hit.match,hit.isolated))
    d=pd.DataFrame(rows,columns=['scenario','scan','line','hz','motion','isolated'])
    d['passed']=d.motion&d.isolated
    summary=[]
    for label,q in d.groupby('scenario'):
        reps=np.zeros(n,int)
        for i,g in q[q.passed].groupby('line'):
            reps[i]=peak_span(g.hz.to_numpy(),g.scan.to_numpy())
        summary.append(dict(scenario=label,lines=n,injected=len(q),motion=q.motion.sum(),
               passed=q.passed.sum(),three_scans=sum(reps>=3),four_scans=sum(reps>=4)))
    results=pd.DataFrame(summary).set_index('scenario')
    print(results.to_string())
    assert results.loc['moving','three_scans']>.95*n
    assert results.loc['shared','passed']==0
    assert results.loc['reversed','motion']==0
    results.to_csv(FIG/'injections.csv')


if __name__=='__main__':run()
