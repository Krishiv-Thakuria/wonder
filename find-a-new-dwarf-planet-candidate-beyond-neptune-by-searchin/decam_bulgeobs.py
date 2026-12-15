"""Resolve the R208 groups and nearby May detections into individual DECam measurements."""
from decam_maydiff import *
from decam_colorid import measure
from decam_panlinks import base,test_id
from decam_colortest import timed,all_visits
extra=['143487_12105','143487_10922','143487_10986']
def download():
    b=base()
    ids=b.id[b.code=='W84'].to_list()+[test_id]+extra
    w=directory/'detail'
    w.mkdir(exist_ok=True)
    raw=measure(pd.DataFrame(dict(id=ids,ndet=0)),w)
    if raw is None:return
    print(raw.groupby('objectid').size().value_counts().to_dict())
    print(raw[raw.objectid.isin(extra[:1]+[test_id])][['objectid','mjd','ra','dec','mag_auto','magerr_auto','flags']].round(6))
    print('R208 positions',len(raw[raw.objectid.isin(ids[:-4])]))
if __name__=='__main__':download()
