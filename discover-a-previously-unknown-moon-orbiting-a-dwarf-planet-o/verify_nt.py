"""One-command regression checks for the published NT33 measurements.

Pass --exposures to add the eight individual exposures. Raises on a missing
product, changed coordinate system or material disagreement with the report.
"""
from photocenter import measure_center
from colors import fit,windows
from nt_motion import *
import json,sys
from contextlib import redirect_stdout
def confirm(j,extra):
    o=products[j]
    download(('2004NT33',o))
    a,w,h=loadobs(o)
    assert abs(h['PC1_1']+1)<1e-5 and abs(h['PC2_2']-1)<1e-5
    assert abs(h['CDELT1']*3600000-100)<.01 and abs(h['CDELT2']*3600000-100)<.01
    u,v,q,dx,dy,r,*_=analyze(image(a,w,3.4,4.1))
    en=np.array([-100*dx,100*dy])
    reference=np.array([[-24.458,-240.506],[73.718,201.613]][j])
    assert np.linalg.norm(en-reference)<5,(o,en)
    assert abs(q-[.149,.178][j])<.02
    color=[fit(image(a,w,*win),dx,dy) for win in windows]
    assert color[0]-color[1]>.12
    shift=measure_center(cache/(o+'.npz'))[1]
    assert shift@en/(np.linalg.norm(shift)*np.linalg.norm(en))>.90
    result=dict(product=o,mjd=h['MJD-AVG'],east_north_mas=en.round(3).tolist(),
                separation_mas=round(r*100,3),amplitude_ratio=round(q,4),
                short_long_ratios=np.round(color,4).tolist(),color_shift_mas=shift.round(3).tolist())
    if extra:
        ids=['jw02418124001_02101','jw04627002001_02101']
        sky=[];loc=[]
        for i in range(1,5):
            name=f'{ids[j]}_0000{i}_nrs1'
            download(('2004NT33',name))
            a,w,h=loadobs(name)
            v=constrained(image(a,w,*[(.9,2.4),(3.35,4.95)][j]))
            sky.append([h['MT_RA'],h['MT_DEC']])
            loc.append(v[:2])
        off=(np.array(sky[0])-sky[-1])*[3600000*np.cos(np.deg2rad(sky[0][1])),3600000]
        drift=loc[-1]-loc[0]
        assert np.isfinite(loc).all() and np.max(np.linalg.norm(loc-en,axis=1))<80
        assert np.linalg.norm(drift)<.1*np.linalg.norm(off)
        result.update(exposure_offsets_mas=np.round(loc,2).tolist(),background_drift_mas=off.round(2).tolist(),observed_drift_mas=drift.round(2).tolist())
    return result
if __name__=='__main__':
    with redirect_stdout(sys.stderr):
        results=[confirm(j,'--exposures' in sys.argv) for j in range(2)]
    print(json.dumps(results,indent=2))
