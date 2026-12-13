"""Gaia DR3 astrometric frame for a small CCD field."""
from sky import DATA
import requests,pandas as pd

def fetch_gaia(ra,dec,radius=.09):
    path=DATA/f'gaia-{ra:.5f}-{dec:.5f}-{radius:.4f}.csv'
    if not path.exists():
        q=f"""SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp,ruwe
             FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),
             CIRCLE('ICRS',{ra},{dec},{radius})) AND phot_g_mean_mag < 21"""
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=150)
        r.raise_for_status()
        if not r.text.startswith('source_id'): raise ValueError(r.text[:700])
        path.write_bytes(r.content)
    return pd.read_csv(path)
if __name__=='__main__':
    from cfht import field
    print(fetch_gaia(*field).describe())
