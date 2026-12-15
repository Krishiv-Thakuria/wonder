"""Replay the two known-object controls and the Nereid check from saved positions."""
import argparse,json,shutil
from pathlib import Path
import numpy as np,pandas as pd
from skyfit import out,fields,root,file,prepare,filtered,get,site,Fit,AS,vec,norm
from skypairs import folder,keys,cols
from skymapper_test import truth,Catalog
from ztf_nightly import dest

saved=Path('measurements')


def freeze():
    pairs=[]
    pilots=[]
    for r in fields().head(18).itertuples():
        w=out/f'{r.tile:03d}'
        b=folder/f'{r.tile:03d}'
        q=json.loads((w/'stats.json').read_text())
        a=json.loads((b/'stats.json').read_text())
        assert q['kept']==a['raw']
        row=dict(tile=r.tile,ra=r.ra,dec=r.dec,radius=r.radius,input=q['raw'],eligible=q['kept'],
                 grouped=q['groups'],quartets=q['total'][-1],pair_input=a['kept'],pairs=a['pairs'],
                 refined=a['refined'],tests=a['tests'],**{f'hit{k}':n for k,n in enumerate(a['hits'])})
        pairs.append(row)
        if r.tile==0:
            x=pd.read_csv(w/'groups.csv')
            x['tile']=r.tile
            pilots.append(x)
        if r.tile==2:
            z=pd.read_csv(b/'orbits.csv.gz')
            assert len(z)==1
            d=prepare(get(filtered(r),200000))
            x=d.iloc[z[keys].values[0]].copy()
            x['r0']=z.r.iloc[0]
            x['tile']=r.tile
            pilots.append(x)
    pd.DataFrame(pairs).to_csv(saved/'skymapper-fields.csv',index=False)
    pd.concat(pilots).to_csv(saved/'skymapper-controls.csv',index=False)
    z=[]
    for i in range(6,24):
        q=json.loads((dest/f'{i:03d}'/'stats.json').read_text())
        q['quartets']=q.pop('sets')[-1]
        z.append(q)
    pd.DataFrame(z).to_csv(saved/'nightly-survey.csv',index=False)
    for p,t in [(out/'009/nereid.csv','skymapper-nereid'),(dest/'023/nereid.csv','ztf-nereid'),
                (out/'009/ephem-sky.csv','nereid-sky'),(out/'009/ephem-ztf.csv','nereid-ztf')]:
        shutil.copyfile(p,saved/(t+'.csv'))


def verify():
    q=pd.read_csv(saved/'skymapper-fields.csv')
    print('SkyMapper',q[['input','eligible','grouped','pair_input','pairs','refined','tests']].sum().to_dict())
    print('offsets',q[[f'hit{k}' for k in range(9)]].sum().to_list())
    print('ZTF',pd.read_csv(saved/'nightly-survey.csv')[['raw','kept','groups']].sum().to_dict())
    cat=Catalog()
    for i,d in pd.read_csv(saved/'skymapper-controls.csv').groupby('tile'):
        name={0:'Eris',2:'Orcus'}[i]
        y=d.rename(columns={'mjd':'mean_epoch','ra':'raj2000','dec':'dej2000'})
        delta,_=truth(cat,name,y)
        assert max(delta)<1.5
        f=Fit(d.mjd.values,site,d.ra.values,d.dec.values,.20)
        f.solve(f.initial(d.r0.median()))
        print(name,len(d),'RMS',f.rms,'catalog max',max(delta))
    for file1,file2,label in [('skymapper-nereid','nereid-sky','object_id'),('ztf-nereid','nereid-ztf','oid')]:
        m=pd.read_csv(saved/(file1+'.csv'))
        a=pd.read_csv(saved/(file2+'.csv'))
        if label=='oid':m=m.rename(columns={'id':'oid'})
        assert set(m[label])==set(a[label])
        err=AS*norm(vec(a.ra,a.dec)-vec(a.jplra,a.jpldec))
        good=a[err<1.5]
        assert set(m[label])==set(good[label])
        print(file1,'groups',len(m),'accepted',len(good),'distinct exposure times',good.mjd.nunique(),
              'RMS',np.sqrt(np.mean(err[err<1.5]**2)))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    verify()
