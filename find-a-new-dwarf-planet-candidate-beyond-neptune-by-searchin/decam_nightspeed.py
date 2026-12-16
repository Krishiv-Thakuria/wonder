"""Distinguish inter-night motion from fast within-night motion on adjacent DECam repeats."""
from decam_nightpair import *
def acquire():
    root=work/'sparse'/'037'
    x=pd.read_csv(root/'positions.csv.gz')
    r=x[x.id=='97585_10947'].iloc[0]
    v=x[(AS*norm(vec(x.ra,x.dec)-vec(r.ra,r.dec))<140.)&(abs(x.mjd-r.mjd)<4.)]
    p=root/'check'
    p.mkdir(exist_ok=True)
    v.to_csv(p/'positions.csv',index=False)
    raw=measure(v,p)
    if raw is None:return
    m=timed(raw,all_visits())
    motion(m)
    examine(pd.DataFrame(dict(id=['97585_11122','97585_10947'])),m)
def motion(m):
    for i,t in m.groupby(m.mjd.astype(int)):
        h=24*(t.mjd.to_numpy()-t.mjd.mean())
        v=vec(t.ra,t.dec)
        b=basis(v[0])[:2].T
        y=AS*(v-v[0])@b
        p=np.c_[np.ones(len(h)),h]
        fit=np.linalg.lstsq(p,y,rcond=None)[0]
        print(i,len(t),'speed',norm(fit[1]),'max',max(norm(p@fit-y)),'span',np.ptp(h),flush=True)
if __name__=='__main__':acquire()
