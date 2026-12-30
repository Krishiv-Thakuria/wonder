"""Match the unique Gaia sample to AllWISE at epoch 2010.5 using IRSA."""
from common import C,O,session
from download import sample
import numpy as np
import pandas as pd
import time,io
from astropy.table import Table


def positions(year=2010.5):
    d=sample().drop_duplicates('GaiaEDR3').sort_values('GaiaEDR3').reset_index(drop=True)
    d['xrow']=d.index
    dt=year-2016.
    d['xra']=d.RA_ICRS+dt*d.pmRA.fillna(0)/3.6e6/np.cos(np.deg2rad(d.DE_ICRS))
    d['xdec']=d.DE_ICRS+dt*d.pmDE.fillna(0)/3.6e6
    return d


FIELDS='designation,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w4mpro,w4sigmpro,w1snr,w2snr,ph_qual,cc_flags,ext_flg,nb,w1rchi2,w2rchi2,moon_lev,var_flg'


def irsa(d,cat='allwise_p3as_psd',fields=FIELDS,radius=6,label='wise'):
    path=C/(label+'-xmatch.tbl')
    if not path.exists():
        time.sleep(3)
        stream=io.StringIO()
        Table({'xrow':d.xrow.values,'ra':d.xra.values,'dec':d.xdec.values}).write(stream,format='ascii.ipac')
        query={'catalog':cat,'spatial':'Upload','uradius':radius,'uradunits':'arcsec',
               'outfmt':'1','selcols':fields}
        r=session.post('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',data=query,
            files={'filename':('coordinates.tbl',stream.getvalue(),'text/plain')},timeout=(15,130))
        if not r.ok or b'RowsRetrieved' not in r.content[:800]:
            raise ValueError(r.status_code,r.text[:600])
        path.write_bytes(r.content)
    return Table.read(path,format='ascii.ipac').to_pandas()


if __name__=='__main__':
    d=positions()
    w=irsa(d)
    print(len(w),w.columns.tolist())


def twomass():
    fields='designation,ra,dec,j_m,j_cmsig,h_m,h_cmsig,k_m,k_cmsig,ph_qual,cc_flg,bl_flg'
    return irsa(positions(2000.),'fp_psc',fields,12,'twomass')


def gaia():
    fields='source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,bp_rp'
    return irsa(positions(2016.),'gaia_dr3_source',fields,20,'gaia')
