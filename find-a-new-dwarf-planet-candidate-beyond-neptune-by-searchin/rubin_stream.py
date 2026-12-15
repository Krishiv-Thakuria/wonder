"""Blind fields of individual exposures, independent of DIA group sizes."""
from rubin_patch import *
from types import SimpleNamespace
import json

stream=base/'stream'


def centers():
    # Start with an independent extraction from the ab1034 region to
    # calibrate recovery. Then survey compact fields bracketing the ecliptic.
    yield 187.585,7.989,61094.,.16
    for dra,ddec in [(0,0),(-.45,0),(.45,0),(0,-.45),(0,.45),(.45,.45),(-.45,.45),(.45,-.45),(-.45,-.45),
                     (.90,0),(-.90,0),(0,-.90),(0,.90)]:
        yield round(186.7+dra,5),round(8.1+ddec,5),61094.,.29
    for dra,ddec in [(0,0),(.32,0),(-.32,0),(0,.32),(0,-.32),(.32,.32),(-.32,.32),(.32,-.32),(-.32,-.32)]:
        yield round(150.1+dra,5),round(2.1+ddec,5),61115.,.20
    for ra,dec,t in [(333.68,-11.84,61226.),(334.60,-15.59,61226.),(346.47,-11.49,61349.),(328.,-6.94,61228.)]:
        yield ra,dec,t,1.48
    # Later season. Choose regions with the most distinct nights in
    # the grouped search, but restore every unassigned exposure.
    from rubin_groups import fields,ecliptic
    for tile in (41,27,26,29,40,39,42,6,25,63,28,80,77,7,24,64,43,44,78,79,30,31,32,33,34,35,36,37,38,45,46):
        ra,dec,r=fields()[tile]
        yield float(ra),float(dec),61285.,min(1.90,r)
    for ra in np.arange(310.,358.,4.):
        for dy in (-2.4,2.4):
            yield float(ra),float(np.round(ecliptic(ra)+dy,5)),61285.,1.69

    # Higher inclinations, away from the best surveyed latitude band.
    for offset in (-13.,10.,-18.,-23.,-28.,-33.):
        for ra in (340.,330.,350.,320.,335.,345.,325.,355.,315.,0.,310.):
            dec=float(np.round(ecliptic(ra)+offset,5))
            if dec<6:yield ra,dec,61285.,2.13


def raw(i):
    ra,dec,t,r=list(centers())[i]
    return region_data(SimpleNamespace(ra=ra,dec=dec,mjd=t),r)


def select(d):
    d=d[(d.ra.notna())&(d.dec.notna())&d.V.between(16.0,25.)&(~d.isnegative)&(~d.isdipole)].copy()
    # Exclude high-significance static repeats more than 12 hours apart.
    from scipy.spatial import cKDTree
    a,b=cKDTree(vec(d.ra,d.dec)).query_pairs(.52/AS,output_type='ndarray').T
    repeated=abs(d.utc.values[a]-d.utc.values[b])>.5
    bad=np.zeros(len(d),bool)
    bad[a[repeated]]=True
    bad[b[repeated]]=True
    return d[~bad].sort_values(['utc','measurement_id']).reset_index(drop=True)


def run(start,stop):
    fails=0
    for i,tag in enumerate(centers()):
        if not start<=i<stop:continue
        if (ROOT/'halt').exists() or (base/'stop').exists() or (stream/'stop').exists():break
        if sum(p.stat().st_size for p in base.glob('*.gz'))>170000000:break
        w=stream/f'{i:03d}'
        if (w/'sample.json').exists():continue
        w.mkdir(exist_ok=True,parents=True)
        print('tile',i,tag,flush=True)
        try:
            a=raw(i)
            if not len(a):
                (w/'empty.json').write_text(json.dumps(dict(tile=i,ra=tag[0],dec=tag[1],time=tag[2],radius=tag[3],received=0)))
                print('no remaining detections',i,flush=True)
                fails=0
                time.sleep(36)
                continue
            d=select(a)
            info=dict(tile=i,ra=tag[0],dec=tag[1],time=tag[2],radius=tag[3],received=len(a),kept=len(d),
                single=int(sum(d.oid==d.measurement_id)),nights=d.utc.astype(int).nunique(),visits=d.visit.nunique())
            print(info,flush=True)
            (w/'sample.json').write_text(json.dumps(info))
            fails=0
        except Exception as e:
            print('missing',str(e)[:150],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
            fails+=1
            if fails>=3:break
        time.sleep(36+35*fails)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=27)
    a=p.parse_args()
    run(a.start,a.stop)
