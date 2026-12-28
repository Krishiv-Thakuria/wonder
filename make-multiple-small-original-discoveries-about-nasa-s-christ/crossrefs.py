"""Independent infrared catalog context for the full sample and selected stars."""
import numpy as np
from astropy.table import Table
from urllib.parse import urlencode
from scipy.spatial import cKDTree
from common import VIZ, asu, members, get
from blink import write_csv
from compare import vsx
from irdata import IRSA
from localgaia import KEYS
from tile import xyz
from seasons import rank, sample


def crossrefs():
    m=members()
    _,a=sample()
    ids=sorted(set(rank(a).seq)|set(KEYS))
    ref=m.loc[ids]
    out=ref[["Mon","2MASS","Gaia","ra","dec"]].copy()
    args=dict(catalog="varwiseext",spatial="Cone",objstr="100.25 +9.75",radius=3600,radunits="arcsec",outfmt=1)
    file=get("varwide.tbl",IRSA+urlencode(args),b"\\",pause=6)
    v=Table.read(file,format="ascii.ipac").to_pandas()
    def viz(name,code):
        return asu(get(name,VIZ+'?-source='+code+'&-c=100.25%20%2B9.75&-c.rd=1&-out.max=50000&-out.add=_RAJ,_DEJ',b'#',pause=6))
    r=viz("rapwide","J/ApJ/794/124")
    z=viz("zhangwide","J/ApJS/281/64")
    b=vsx()
    for label,table,ra,dec,cols in [
        ("varwise",v,"ra","dec",["designation","vartype","w2_amp"]),
        ("rapson",r,"_RAJ2000","_DEJ2000",["ID","Class"]),
        ("zhang",z,"_RAJ2000","_DEJ2000",["WISEA","VType"]),
        ("vsx",b,"RAJ2000","DEJ2000",["Name","Type","Period"])]:
        d,i=cKDTree(xyz(table[ra].astype(float),table[dec].astype(float))).query(xyz(ref.ra,ref.dec))
        selected=table.iloc[i].set_index(ref.index)
        # Three arcsec for positional context. Keep exact offsets and IDs to audit blends.
        good=d*206265<3
        for col in cols:
            out[label+"_"+col]=selected[col].where(good)
        out[label+"_as"]=np.where(good,d*206265,np.nan)
        print(label,"matched",good.sum(),"of",len(out))
    write_csv(out.reset_index(),"crossrefs")
    print(out.loc[KEYS,["Mon","varwise_designation","rapson_Class","zhang_WISEA","vsx_Name"]].to_string())


if __name__=="__main__":
    crossrefs()
