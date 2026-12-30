"""Gaia DR3 fields for the strongest surviving hour-scale dips."""
from xmatch import irsa,positions
import numpy as np
import pandas as pd
from field import target
from common import O
CASES=[(872529354,99),(22868366,109),(163648025,99),(60040774,108),
       (33003331,98),(41831549,105),(1992708931,95),(1398362320,91),(401283890,100)]


def catalogs():
    fields='source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,bp_rp,phot_variable_flag'
    q=pd.DataFrame([target(t,s) for t,s in CASES]).rename(columns={'RA_ICRS':'xra','DE_ICRS':'xdec'})
    q['xrow']=q.tic
    return irsa(q,'gaia_dr3_source',fields,155,'dipfields')


if __name__=='__main__':
    d=catalogs()
    for t,s in CASES:
        a=d[d.xrow_01==t].nsmallest(5,'phot_g_mean_mag')
        print(t,s)
        print(a[['source_id','ra','dec','dist_x','phot_g_mean_mag','phot_variable_flag']].round(5).to_string(index=False))
