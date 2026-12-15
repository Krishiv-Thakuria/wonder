"""Audit unidentified objects in the Gaia DR4 solar system release."""
from survey_api import ROOT,write
from io import BytesIO
import requests,pandas as pd,numpy as np,hashlib,argparse,time

store=ROOT/'gaia4'
url='https://gea.esac.esa.int/tap-server/tap/sync'


def query(sql,limit=50000):
    sql=' '.join(sql.split())
    path=store/(hashlib.sha256(sql.encode()).hexdigest()[:20]+'.csv.gz')
    if not path.exists():
        if (ROOT/'halt').exists() or (store/'stop').exists():raise RuntimeError('paused')
        store.mkdir(exist_ok=True,parents=True)
        p=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=limit)
        r=requests.get(url,params=p,timeout=130)
        if not r.ok:print(r.status_code,r.text[:380])
        r.raise_for_status()
        if r.content.lstrip().startswith(b'<') or not r.content.endswith(b'\n'):raise ValueError(r.content[:300])
        write(path,r.content)
    a=pd.read_csv(path,low_memory=False)
    if len(a)>=limit:raise ValueError('row limit')
    return a


def schema():
    q=query("SELECT table_name,column_name,datatype,description FROM tap_schema.columns WHERE table_name LIKE 'gaiadr4.sso%'")
    print(q.groupby('table_name').size())
    for name,d in q.groupby('table_name'):
        print(name,' '.join(d.column_name))


def data(control=False):
    mask='s.type=5' if not control else 's.number_mp IN (134340,136199,90377,136108,136472,225088,50000,90482,20000,28978,38628,307261,19521)'
    sql=f"""SELECT s.denomination,o.source_id,o.transit_id,o.epoch,o.epoch_utc,o.ra,o.dec,o.ra_error_random,o.dec_error_random,
      o.ra_dec_correlation_random,o.ra_error_systematic,o.dec_error_systematic,o.ra_dec_correlation_systematic,
      o.g_mag,o.position_angle_scan,o.x_gaia,o.y_gaia,o.z_gaia,o.fov,o.astrometric_outcome_transit
      FROM gaiadr4.sso_source AS s JOIN gaiadr4.sso_observation AS o ON s.source_id=o.source_id WHERE {mask}"""
    return query(sql)


if __name__=='__main__':schema()
