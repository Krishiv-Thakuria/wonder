"""Summarize the TESS measurements, rescan and artificial source tests."""
from tess_clean import base,cases,argparse,Path
import pandas as pd
import numpy as np,shutil

saved=Path('measurements')


def summary(name,freeze=False,single=True):
    key=name.replace(' ','')
    files=['scores','scan','other','added']+(['single'] if single else [])
    data={}
    for item in files:
        fn=key+'-'+item+'.csv'
        dest=saved/('tess-'+fn)
        if freeze:
            dat=pd.read_csv(base/fn)
            if item=='single':
                assert len(dat)==120 and len(dat[['dx','dy','flux']].drop_duplicates())==120
            shutil.copyfile(base/fn,dest)
        data[item]=pd.read_csv(dest)
    print(name)
    p=data['scores']
    assert len(p)==2 and set(p.sha)==set(data['scan'].sha)
    print(p[['label','frames','total','flux','controls','exceed']].round(4).to_string(index=False))
    print('weakest time section',p.filter(regex='^seg').iloc[0].min(),'omission floor',p.filter(regex='^omit').iloc[0].min())
    for item in ['scan','other']:
        z=data[item]
        best=z[z['rank']==0]
        print(item,best[[x for x in ['direction','score','tested','paths','offset'] if x in best]].round(4).to_string(index=False))
    for item in [x for x in files if x in ['added','single']]:
        a=data[item]
        a['pass7']=(a.score>7)&(a.positive>=4)
        print(item,a.groupby('flux').agg(n=('score','size'),passed=('pass7','sum'),median=('score','median')).round(4).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',choices=list(cases))
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--joint-only',action='store_true')
    a=p.parse_args()
    summary(a.name,a.freeze,not a.joint_only)
