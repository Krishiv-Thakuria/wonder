"""Fit the additional measurements without redownloading 107 survey regions."""
from pathlib import Path
import argparse,subprocess
import pandas as pd
import survey_extend as se

# At least two matching nights inside the common control footprint, at
# 0.4 arcsec using the archive-only fit, with no comparably strong translation.
primary=['2015 GA58','2015 GS50','2015 GU56','2015 HC195',
         '2015 HG199','2015 KF176','2019 JP152','2025 TW77']


def replay(all_names=False):
    x=pd.read_csv('measurements/extension107.csv')
    assert x.id.is_unique and not x.duplicated(['name','expnum']).any()
    cat=se.Catalog()
    parser=se.DATA/'parse'
    if not parser.exists():
        subprocess.run(['c++','-O3','-std=c++17','parse.cpp','-o',str(parser)],check=True)
    se.dest=se.ROOT/'archived-replay'
    se.dest.mkdir(parents=True,exist_ok=True)
    output=[]
    for name,d in x.groupby('name'):
        if not all_names and name not in primary:continue
        try:
            rec=se.solution(cat,name,d.sort_values('mid'))
        except ValueError as err:
            print('check current archive for',name,str(err),flush=True)
            continue
        rec['primary']=name in primary
        output.append(rec)
        print(name,rec['old'],rec['new'],rec['nights'],round(rec['predRMS'],4),
              round(rec['heldMax'],4),flush=True)
        pd.DataFrame(output).to_csv(se.dest/'summary.csv',index=False)
    a=pd.DataFrame(output)
    for label,z in [('all',a),('primary',a[a.primary])]:
        print(label,'bodies',len(z),'measurements',z.new.sum(),'nights summed by object',
              z.nights.sum(),'largest held error',z.heldMax.max(),'largest prior error',z.predMax.max())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--all',action='store_true')
    replay(p.parse_args().all)
