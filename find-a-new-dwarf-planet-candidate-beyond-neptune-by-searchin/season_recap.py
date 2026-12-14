"""Compact summary of the 107-field multi-year search and its rejection tests."""
import argparse,json
import pandas as pd,numpy as np
from survey_api import ROOT


def aggregate():
    f=ROOT/'fifth'
    x=pd.read_csv(f/'audit.csv')
    y=pd.read_csv(f/'veto.csv').sort_values('offset').drop_duplicates('tag')
    x=x.merge(y,on='tag',how='left',validate='one_to_one')
    s=pd.DataFrame([json.loads((f/'support'/(tag+'.json')).read_text()) for tag in x.tag])
    x=x.merge(s,on='tag',validate='one_to_one')
    x['reason']=np.select([x.known_max<1,x.fast,x.tag.isin(['0002-2215-38197','0007-348-12861']),
          x.tag.isin(['0069-99-26239','0069-302-47984'])],['known','fast catalog match','failed image check','fast measured trail'],
          default='weak prediction')
    return x


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--frozen',action='store_true')
    args=cli.parse_args()
    if args.frozen:
        a=pd.read_csv('measurements/multiyear107.csv')
    else:
        a=aggregate()
        a.sort_values('tag').to_csv(ROOT/'multiyear107.csv',index=False)
    print(a.groupby('reason').agg(rows=('tag','size'),sets=('ids','nunique')))
    print(len(a),'paths',a.ids.nunique(),'sets')
    print(a[a.reason.eq('weak prediction')][['tag','groups','max_miss','additional','peri']].to_string(index=False))
    v=a[a.fast]
    print('fast matches',v.source.nunique(),'distinct positions',v.offset.max(),'max distance',v.speed.min(),'min speed')
    assert v.source.notna().all()
    assert (v.offset<1.25).all() and (v.speed>6).all() and (v.deltaV.abs()<2).all()
