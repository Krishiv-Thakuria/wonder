"""Check for unrelated light at the proposed positions using deep coadds."""
import time
import pandas as pd
from survivor_refs import score
from survey_api import ROOT


def run():
    d=pd.read_csv('measurements/bridge56.csv')
    positions=[d[d.path=='056-98525-68233']]
    s=pd.read_csv('measurements/gri-refit.csv')
    v=pd.read_csv('measurements/gri-six.csv').set_index('id')
    for r in s[s.hold<1].sort_values('n',ascending=False).drop_duplicates('path').itertuples():
        positions.append(v.loc[r.ids.split()].reset_index().assign(path=r.path))
    target=ROOT/'crowded-stars.csv'
    ROOT.mkdir(exist_ok=True,parents=True)
    records=[]
    failed=0
    for d in positions:
        for r in d.itertuples():
            if (ROOT/'halt').exists():return
            try:
                z=score('dense-ref-'+r.id,(r.ra,r.dec))
                records.append(dict(path=r.path,id=r.id,ra=r.ra,dec=r.dec,**z))
                print(r.id,'signal',z.get('score'),'higher',z.get('higher'),flush=True)
                pd.DataFrame(records).to_csv(target,index=False)
                failed=0
            except Exception as ex:
                print('failed',r.id,repr(ex)[:105],flush=True)
                failed+=1
                if failed>=3:return
                time.sleep(20)


if __name__=='__main__':run()
