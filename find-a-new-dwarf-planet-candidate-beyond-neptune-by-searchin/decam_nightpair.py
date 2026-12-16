"""Investigate repeated groups on consecutive nights in the southern equatorial field."""
from decam_arcprior import examine
from decam_colorcheck import *
w=work/'sparse'/'035'
out=w/'pairs'
pairs=[['97524_14678','97524_14908'],['97012_14033','97012_14263'],['98548_7711','98548_11678']]
def data():
    z=pd.read_csv(w/'follow'/'measure.csv.gz')
    keys=[u for p in pairs for u in p]
    return timed(z[z.objectid.isin(keys)],all_visits())
def check():
    m=data()
    a=pd.DataFrame(dict(id=[u for p in pairs for u in p]))
    examine(a,m)
if __name__=='__main__':check()
