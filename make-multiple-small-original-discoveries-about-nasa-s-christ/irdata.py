"""Public infrared observations of optically selected candidate members."""
from urllib.parse import urlencode
from astropy.table import Table
from common import get, members

COLS = ("ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1snr,w2snr,w1rchi2,w2rchi2,"
        "cc_flags,ph_qual,qual_frame,qi_fact,saa_sep,moon_masked,nb,na,scan_id,frame_num")
IRSA = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?"


def infrared(k):
    row = members().loc[k]
    args = dict(catalog="neowiser_p1bs_psd",spatial="Cone",objstr=f"{row.ra} +{row.dec}",
                radius=5,radunits="arcsec",outfmt=1,selcols=COLS)
    path = get(f"wise{k}.tbl",IRSA+urlencode(args),b"\\",pause=10)
    df = Table.read(path,format="ascii.ipac").to_pandas()
    for col in ("cc_flags","ph_qual","moon_masked"):
        df[col] = df[col].astype(str).str.strip()
    return df.sort_values("mjd")


if __name__ == "__main__":
    for k in (4877,5249,5106,5645,5988,5360,4165,5809,6055,3952,4511,4451,6716):
        try:
            df=infrared(k)
            print(k,len(df),df[["w1mpro","w2mpro","w1rchi2","w2rchi2","dist"]].median().round(3).to_dict(),flush=True)
        except Exception as e:
            print("Unavailable",k,e,flush=True)
