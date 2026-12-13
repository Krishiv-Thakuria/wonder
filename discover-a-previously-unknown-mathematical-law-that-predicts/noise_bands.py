"""Post hoc stratification by the original scale relative to added noise."""
from pathlib import Path
import numpy as np
import pandas as pd
from tracks import series
from design import features
from inference import results

def scales(split):
    out=[]
    for tr in series(split):
        d=features(tr)
        if d is not None:
            out.append(dict(study=tr.meta['id'],animal=tr.animal,n=len(d),scale=d.scale.iat[0]))
    return pd.DataFrame(out)

def by_band(split,scale):
    keys=['study','animal','n']
    root=Path('results')
    orig=pd.read_csv(root/f'{split}_main.csv').query("scenario=='main'")[keys+['local','field']]
    data=pd.read_csv(root/f'{split}_noise.csv')
    d=data.merge(scale,on=keys,validate='many_to_one').merge(orig,on=keys,validate='many_to_one')
    assert len(d)==len(data)==len(orig)*3
    ratio=d.scale/d.scenario.str[:-1].astype(int)
    label=pd.cut(ratio,[0,1,5,20,np.inf],labels=['under1','1to5','5to20','atleast20'],right=False)
    d['scenario']=d.scenario+'_'+label.astype(str)
    d['original_gain']=d.local-d.field
    pairs=[('field','local'),('shared_field','shared_local'),('split_field','split_local'),
           ('recorded_field','recorded_local'),('split_gain','shared_gain')]
    stats=results(d,pairs)
    stats.loc[stats.model=='split_gain','relative']=np.nan
    stats.to_csv(root/f'{split}_noise_bands.csv',index=False,float_format='%.10g')
    print(split,stats[stats.scenario.str.startswith('10m_')].pivot(
        index=['scenario','tracks','clusters'],columns='model',values='gain').round(5).to_string())

if __name__=='__main__':
    for split in ['test','reserve']:
        s=scales(split)
        by_band(split,s)
