"""Expand the multi-night search to brighter alerts over larger unobscured areas."""
from rubin_dec_sky import *
from rubin_stream import centers
from sky import vec,norm,AS
from rubin_tap import fetch
from rubin_patch import request
from types import SimpleNamespace
area=base/'brighter'

def targets():
    # Probe well-separated longitudes before filling in the high latitude strip.
    seen=[(x,y,r) for x,y,t,r in list(centers())[23:82]]
    for off in (15.,-14.,-8.,8.,-20.,0.,-26.,20.,-32.):
        for ra in (332.,344.,320.,356.,308.,296.,8.,284.,20.,350.,338.,326.,314.,302.,290.,14.,2.,278.,26.):
            dec=round(float(ecliptic(ra)+off),5)
            if dec>8.:continue
            rad=2.86 if abs(off)>=8. else 2.15
            if any(AS*norm(vec(ra,dec)-vec(x,y))/3600<.75*(rad+r) for x,y,r in seen):continue
            seen.append((ra,dec,rad))
            yield ra,dec,rad
    for off in (-14.,-6.,6.,-22.,0.,-30.):
        for ra in (186.,174.,198.,210.,162.,222.,192.,180.,204.,216.,168.,228.):
            dec=round(float(ecliptic(ra)+off),5)
            if dec>10.:continue
            rad=2.15 if abs(off)<8 else 2.86
            yield ra,dec,rad

def load(k):
    ra,dec,r=list(targets())[k]
    epoch=61100. if ra>140 and ra<245 else 61285.
    q=request(SimpleNamespace(ra=ra,dec=dec,mjd=epoch),r)
    q=q.replace('l.psfflux>620','l.psfflux>2450 AND o.deltamjd<1.5')
    d=fetch(q)
    if len(d)==0:return d
    d=d[(d.ssobjectid.fillna(0)==0)&(~d.isnegative)&(~d.isdipole)&d.ra.notna()&d.dec.notna()].copy()
    d=d.drop_duplicates('measurement_id')
    if not len(d):return d
    d['utc']=Time(d.mjd.to_numpy(),format='mjd',scale='tai').utc.mjd
    d['mag']=31.4-2.5*np.log10(d.psfflux)
    d['V']=d.mag+d.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=130)
    p.add_argument('--link',type=float)
    a=p.parse_args()
    if a.link is not None:
        from rubin_dec_link import run
        run(a.link,area,targets,load)
    else:gather(a.start,a.stop,area,targets,load)
