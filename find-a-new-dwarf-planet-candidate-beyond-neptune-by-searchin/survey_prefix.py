"""Analyze a reproducible prefix of the very crowded field 28 search."""
import io
import numpy as np,pandas as pd
from survey_api import ROOT
from survey_match import coordinates
from survey_download import fields
import survey_dense as dense
from survey_long import process,folder
from sky import rows


def run():
    field=ROOT/'dense28'
    out=ROOT/'prefix28'
    out.mkdir(exist_ok=True)
    q=pd.read_csv(field/'all.csv.gz')
    center=dict(fields())[28][:2]
    a=q[(q['flags']==0)&(q.bsemi>.6*q.asemi)&(q.fwhm/q.seeing).between(.65,1.45)&(q.err<.16)]
    d=a[a['filter'].isin(list('gri'))]
    p=coordinates(d,center)
    d=d.iloc[np.lexsort((p[:,1],p[:,0]))].reset_index(drop=True)
    # The writer enumerates first visits in increasing time. Only use
    # complete records, through a first-visit boundary it has already passed.
    text=(field/'gri.csv').read_bytes()
    seeds=pd.read_csv(io.BytesIO(text[:text.rfind(b'\n')+1]))
    assert d.mjd.iloc[seeds.i.max()]>d.mjd.iloc[100000]
    seeds=seeds[d.mjd.to_numpy()[seeds.i]<d.mjd.iloc[100000]].copy()
    ids=seeds[['i','j','k','l']].values
    seeds['span']=np.ptp(d.mjd.values[ids],axis=1)
    seeds['H']=np.median(d.V.values[ids],axis=1)+10*np.log10(seeds.g.values)
    good=seeds[(seeds.rms<.16)&(seeds.span>15)&(seeds.H<6.1)].sort_values('rms').head(500)
    print('ordered',len(d),'boundary',d.mjd.iloc[100000],'seeds',len(seeds),'selected',len(good),flush=True)
    dense.dest=out
    if not (out/'gri-result.csv').exists():dense.check(q,d,good,'gri')
    v=pd.read_csv(out/'gri-result.csv')
    w=v[(v.rms<.08)&(v.H<5.85)].sort_values('rms').head(50)
    print('testing',len(w),'with old data',flush=True)
    folder.mkdir(exist_ok=True)
    raw=rows()
    raw=raw[(raw['mjd']>52000)&(raw['mjd']<61500)]
    for r in w.itertuples():
        key=f'prefix28-gri-{r.seed}'
        if (ROOT/'halt').exists():break
        if (folder/(key+'.json')).exists():continue
        process(key,d[d.id.isin(r.ids.split())].copy(),raw)


if __name__=='__main__':run()
