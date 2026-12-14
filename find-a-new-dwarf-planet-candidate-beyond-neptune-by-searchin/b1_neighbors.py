"""Check DR2 measurements and static objects near independent B1 visits."""
from survey_api import nsc,write
from b1_archive import folder
from sky import norm,AS,vec
import pandas as pd
import time


def run():
    if not (folder/'earlyvisits.csv').exists():
        from b1_full import earlier_visits
        from b1_archive import model
        earlier_visits(model())
    d=pd.read_csv(folder/'earlyvisits.csv')
    for r in d[d.expnum.isin([770035,770596,772278,783832,669465,669466])].itertuples():
        path=folder/f'near-{r.expnum}.csv.gz'
        sql=f"""select id,ra,dec,ndet,deltamjd,mjd,rmag,gmag,zmag,flags
             from nsc_dr2.object where q3c_radial_query(ra,dec,{r.pred_ra:.8f},{r.pred_dec:.8f},0.012)"""
        if not path.exists():
            data=nsc(' '.join(sql.split()),timeout=120)
            if not data.startswith(b'id,ra,dec'):raise ValueError('unexpected service response')
            write(path,data)
            time.sleep(8)
        x=pd.read_csv(path)
        x['sep']=AS*norm(vec(x.ra,x.dec)-vec(r.pred_ra,r.pred_dec))
        a=x[x.deltamjd>30]
        print('exposure',r.expnum,'nearest static',a.sep.min(),flush=True)
        print(x.nsmallest(2,'sep').round(6).to_string(index=False),flush=True)


if __name__=='__main__':run()
