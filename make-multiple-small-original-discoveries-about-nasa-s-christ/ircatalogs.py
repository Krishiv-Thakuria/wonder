"""Audit infrared positions in the same sky patch using independent catalogs."""
import numpy as np
from astropy.table import Table
from urllib.parse import urlencode
from common import VIZ, members, get, asu
from blink import write_csv
from irdata import IRSA


def query(n,code):
    return asu(get(n,VIZ+'?-source='+code+'&-c=100.23%20%2B9.6&-c.rd=0.27&-out.max=20000&-out.add=_RAJ,_DEJ',
                   b'#',pause=6))


def audit():
    rapson=query("rapson","J/ApJ/794/124")
    zhang=query("zhang","J/ApJS/281/64")
    args=dict(catalog="varwiseext",spatial="Cone",objstr="100.23 +9.6",radius=972,radunits="arcsec",outfmt=1)
    f=get("varwise.tbl",IRSA+urlencode(args),b"\\",pause=6)
    var=Table.read(f,format="ascii.ipac").to_pandas()
    print(len(rapson),len(zhang),len(var))
    rows=[]
    for k,s in members().loc[[4877,5360,5106,5249,5988]].iterrows():
        def distance(ra,dec):
            return np.hypot((ra.astype(float)-s.ra)*np.cos(np.deg2rad(s.dec)),dec.astype(float)-s.dec)*3600
        rp=distance(rapson._RAJ2000,rapson._DEJ2000)
        zv=distance(zhang._RAJ2000,zhang._DEJ2000)
        vw=distance(var.ra,var.dec)
        r=rapson.loc[rp.idxmin()]
        assert rp.min()<1
        rec=dict(seq=k,Mon=s.Mon,rapson_id=r.ID,rapson_class=r.Class,rapson_offset=rp.min(),
                 nearest_zhang_arcsec=zv.min(),nearest_varwise_arcsec=vw.min())
        if vw.min()<3:
            v=var.loc[vw.idxmin()]
            rec.update(varwise=v.designation,predicted=v.vartype,confidence=v.confidence,
                       simbad_catalog_label=v.simbad_type,w2_amp=v.w2_amp,period1=v.period1,period2=v.period2)
        rows.append(rec)
    print(write_csv(rows,"ir_catalogs").round(3).to_string(index=False))


if __name__=="__main__":
    audit()
