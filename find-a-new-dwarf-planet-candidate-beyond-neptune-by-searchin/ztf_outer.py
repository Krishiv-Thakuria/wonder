"""Try a pair in the first or last season, skipping no-date broker singletons."""
import ztf_oppositions as search
from ztf_oppositions import *
from pan_closer import build as edges
from ztf_sparse import trial
from ztf_pluto import separation
def scan_edges(f,d,center,w,lower):
    q,n=trial(f,d,center,w/'edges.part',gap=90.,span=3180.,minimum=.8)
    a=fitall(d,q,center,station=site,minimum=lower) if len(q) else q
    return n,a
def double(i,d):
    first=reduced(i,d)
    last=reduced(i,d.iloc[::-1])
    ids=set(first.id)|set(last.id)
    # A test particle is singular at Pluto itself. Remove such seeds
    # before orbit fitting, while keeping the original rows for checks.
    return d[d.id.isin(ids)&(separation(d)>1.5)].reset_index(drop=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--begin',type=int,default=0)
    p.add_argument('--end',type=int,default=236)
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    search.home=root/'edge-groups'
    search.build=edges
    search.scan=scan_edges
    search.reduced=double
    search.run(a.begin,a.end,34,7800,a.minutes)
