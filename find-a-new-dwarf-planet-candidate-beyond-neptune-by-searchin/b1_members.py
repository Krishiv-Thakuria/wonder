"""Identify constituent measurements of NSC groups on the 2019 B1 trail."""
import pandas as pd,numpy as np
import re
from survey_api import nsc,write
from b1_archive import folder,model
from survey_fields import exposures
from sky import vec,AS,norm


def members():
    q=pd.concat([pd.read_csv(folder/f'b1-{day}-hits.csv') for day in (58723,58753)])
    ids=q.id.tolist()
    assert all(re.fullmatch(r'\d+_\d+',x) for x in ids)
    file=folder/'members.csv.gz'
    if not file.exists():
        where=','.join("'"+x+"'" for x in ids)
        sql=f"""select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,fwhm,flags,measid,
                objectid,exposure,filter from nsc_dr2.meas where objectid in ({where})"""
        data=nsc(' '.join(sql.split()),timeout=350)
        if not data.startswith(b'mjd,ra,dec'):raise ValueError('bad table')
        write(file,data)
    d=pd.read_csv(file)
    print('objects',len(q),'reported',q.ndet.sum(),'read',len(d))
    e=exposures()
    z=d.merge(e[['exposure','exptime','expnum']],on='exposure',validate='many_to_one')
    z['mid']=z.mjd+z.exptime/172800.
    f=model()
    rd,c,_=f.predict(z.mid.values,'W84')
    z['error']=norm(vec(*rd.T)-vec(z.ra,z.dec))*AS
    old=pd.read_csv('measurements/b1.csv')
    z['dt']=abs(z.mid.values[:,None]-old.mjd.values).min(axis=1)*86400
    z['new']=z.dt>2
    z=z.sort_values('mid')
    z.to_csv(folder/'merged.csv',index=False)
    print(z.groupby(z.mid.astype(int)).agg({'error':['size','median','max'],'new':'sum'}).round(3))
    print('added',sum(z.new),'max',z[z.new].error.max(),flush=True)


if __name__=='__main__':members()
