"""Search beyond the original five-arcsecond two-body window.

Regroup the extra positions into separate visits. Do not let one coincidental
point far from the correct orbit spoil an otherwise promising prediction.
"""
from sky import DATA,rows
from fourth import load_seeds
from all_fourth import run as scan
from quick import measure
from verify_visits import run as verify
from pathlib import Path
import pandas as pd,numpy as np

def run(source):
    tag='outer-'+source
    f=DATA/tag
    f.mkdir(exist_ok=True)
    a,s=load_seeds(source)
    s.to_csv(f/'selected.csv',index=False)
    a.to_csv(f/'batch0.csv',index=False)
    scan(tag,30.)
    e=pd.read_csv(f/'cube.csv')
    e.to_csv(f/'raw.csv',index=False)
    row=rows()[e.row.values]
    e['t']=row['mjd']
    e['code']=row['code'].astype(str)
    e['name']=row['name'].astype(str)
    # Keep each observed station, label and half-day visit separately.
    e=e.sort_values(['seed','code','name','t'])
    change=e[['seed','code','name']].ne(e[['seed','code','name']].shift()).any(axis=1)|(e.t.diff()>.5)
    e['visit']=change.cumsum()
    z=e.groupby('visit').agg(parent=('seed','first'),near=('sep','min'),far=('sep','max'))
    n=z.groupby('parent').size()
    # Include visits straddling the old boundary or separated from other
    # matches that were previously fit jointly.
    choose=z[(z.far>=5)|(z.parent.map(n)>1)].copy()
    print(source,'total remote visits',len(z),'beyond 5',sum(z.near>=5),
          'multiple visits',sum(n>1),'selected visits',len(choose),flush=True)
    if not len(choose):return
    choose['id']=np.arange(len(choose))
    b=a.loc[choose.parent].reset_index(drop=True)
    b.to_csv(f/'batch0.csv',index=False)
    y=e[e.visit.isin(choose.index)].copy()
    y['parent']=y.seed
    y['seed']=y.visit.map(choose.id)
    y.to_csv(f/'cube.csv',index=False)
    measure(tag,16.)
    verify(tag)
    d=pd.read_csv(f/'rapid.csv')
    print('nearest held-out RMS after initial orbit correction')
    print(d[d.training<.30].nsmallest(5,'held').round(4).to_string(index=False))
if __name__=='__main__':
    for source in ['expanded','sparse']:run(source)
