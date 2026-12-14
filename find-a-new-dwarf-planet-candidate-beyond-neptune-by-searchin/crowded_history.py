"""Seek other years of support and look for conflicts in anonymous optical groups."""
import argparse
from pathlib import Path
import pandas as pd,numpy as np
from crowded_confirmation import cols
from dense_validation import out
from survey_long import process,rows,folder
from known import intersections
from sky import AS,vec,norm


def run(band,frozen):
    p=Path('measurements') if frozen else out
    z=pd.read_csv(p/(band+'-refit.csv'))
    x=pd.read_csv(p/(band+'-six.csv')).set_index('id')
    raw=rows()
    w=raw[(raw['mjd']>52000)&(raw['mjd']<61500)]
    folder.mkdir(exist_ok=True,parents=True)
    for r in z[z.hold<1].sort_values(['n','hold'],ascending=[False,True]).itertuples():
        d=x.loc[r.ids.split()].sort_values('mjd').reset_index()
        key='dense28-'+r.path+'-'+'-'.join(r.added.split())
        print('testing',key,flush=True)
        if (folder/(key+'.json')).exists():continue
        state=np.array([getattr(r,col) for col in cols])
        matches=intersections(state,r.epoch)
        matches.to_csv(folder/(key+'-near.csv'),index=False)
        print('nominal',len(matches),'within one arcsec',sum(matches.sep<1.),flush=True)
        for name,code,day in matches[['name','code','mjd']].itertuples(index=False,name=None):
            a=w[(w['code']==code.encode())&(abs(w['mjd']-day)<.45)]
            a=a[np.char.strip(a['name'])==name.encode()]
            if len(a)<2:continue
            j=a['mjd'].argsort()
            v=vec(a['ra'][j],a['dec'][j])
            speed=AS*norm(v[0]-v[-1])/(np.ptp(a['mjd'])*24.)
            print('near',name,code,'whole night',len(a),'speed',round(speed,2),flush=True)
        process(key,d,w)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    p.add_argument('--band',default='gri',choices=['gri','z'])
    a=p.parse_args()
    run(a.band,a.frozen)
