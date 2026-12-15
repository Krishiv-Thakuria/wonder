"""Retrieve public Gaia DR3 field anchors."""
from niri import *
def gaia(date,ra,dec):
    p=cache/('gaia'+date+'.csv')
    if not p.exists():
        q=f"""SELECT TOP 500 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.031)) ORDER BY phot_g_mean_mag"""
        b=subprocess.check_output(['curl','-fsSG','--max-time','90','https://gea.esac.esa.int/tap-server/tap/sync','--data-urlencode','QUERY='+q,'-d','REQUEST=doQuery','-d','LANG=ADQL','-d','FORMAT=csv'])
        if b'source_id,' not in b[:100]:print(b[:300]);return
        p.write_bytes(b)
    print(date,len(p.read_text().splitlines()))
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]=='J':
            h=fits.getheader(cache/rs[0]['filename'])
            gaia(key[0],h['RA'],h['DEC'])
