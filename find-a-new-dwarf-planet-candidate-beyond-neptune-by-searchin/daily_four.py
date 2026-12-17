"""Isolate the incremental observations in snapshot four, retaining multiplicities."""
from daily_next import *
import daily_next,sys
from collections import Counter
old=root
latest=ROOT/'fourth_snapshot'
def cancel(a,b):
    assert a.dtype.itemsize==48 and b.dtype==a.dtype
    # Ignore only the four-byte archive line index, as in daily_change.cpp.
    taken=Counter(r.tobytes()[:44] for r in b)
    keep=[]
    for k,r in enumerate(a):
        key=r.tobytes()[:44]
        if taken[key]:taken[key]-=1
        else:keep.append(k)
    return a[np.array(keep,int)]
def snapshot():
    daily_next.root=latest
    daily_next.run()
def delta():
    def read(folder,key):
        return np.fromfile(folder/(key+'.bin'),dtype=dtype)
    # Relative to the same base snapshot, added_new - added_old
    # + removed_old - removed_new is the difference of the new catalogs.
    plus=np.r_[read(latest,'added'),read(old,'removed')]
    minus=np.r_[read(old,'added'),read(latest,'removed')]
    change=latest/'increment'
    change.mkdir(exist_ok=True)
    daily_change.folder=change
    if not (change/'Distant.txt').exists():(change/'Distant.txt').symlink_to((latest/'Distant.txt').resolve())
    for key,a,b in [('added',plus,minus),('removed',minus,plus)]:
        new=cancel(a,b)
        new.tofile(change/(key+'.bin'))
        print('increment',key,len(new),flush=True)
        profile(key)
if __name__=='__main__':
    if '--snapshot' in sys.argv:snapshot()
    delta()
