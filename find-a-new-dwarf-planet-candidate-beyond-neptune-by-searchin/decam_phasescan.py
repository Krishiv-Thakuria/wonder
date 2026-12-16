"""Test short VR and multi-filter DECam arcs against prior orbits with the phase omitted."""
from decam_phaseprior import check
from decam_angulargraph import all_visits,work,points
from decam_vrcampaign import root,stop,pd,time
import sys

def candidates(vr):
    if vr:
        for p in sorted(root.glob('*/arc-*/summary.csv')):
            w=p.parent
            yield w,pd.read_csv(w/'extended.csv')
    else:
        ex=all_visits()
        for p in sorted(work.glob('1???/groups.csv'),reverse=True):
            w=p.parent
            if stop():return
            a=pd.read_csv(p)
            a=a[(a.matched==0)&(a.rms<.20)&(a.chi<35)&(a.n>=6)&(a.days>.7)]
            if not len(a):continue
            m=points(w,ex)
            if m is None:continue
            for r in a.itertuples():
                q=w/('prior-'+str(r.k))
                q.mkdir(exist_ok=True)
                x=m[m.objectid.isin(r.ids.split())]
                if len(x)==r.n:yield q,x

def scan(vr=True):
    for w,x in candidates(vr):
        if stop():return
        if (w/'screened').exists():continue
        d=check(x,limit=5)
        if len(d):
            d.to_csv(w/'phase-test.csv',index=False)
            h=d.iloc[0]
            print(w.parent.name,w.name,len(x),h.id,*[round(float(z),4) for z in (h.gap,h.score,h.rms,h.motion)],flush=True)
        else:print(w.parent.name,w.name,len(x),'none',flush=True)
        (w/'screened').touch()

if __name__=='__main__':
    if '--live' in sys.argv:
        t=time.monotonic()+146*60.
        while not stop() and time.monotonic()<t:
            scan()
            time.sleep(113)
    else:scan('--archive' not in sys.argv)
