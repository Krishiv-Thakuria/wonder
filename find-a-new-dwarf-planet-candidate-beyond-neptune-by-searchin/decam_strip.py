"""Relax the single-detection restriction along the 2013 and 2014 arcs."""
from decam_bridge import *
from skymapper import get,cone,file
def boxes():
    # Observation sites use start times in NSC. Keep sub-night associations.
    yield 56417,269.566,-27.049,.036,.016
    yield 56454,268.815,-27.005,.041,.018
    for night,dec in [(56831,-26.358),(56814,-26.385),(56788,-26.415),(56839,-26.344)]:
        for ra in (268.08,268.46,267.70,267.32,268.84,269.22,269.60,269.98,270.36,270.74,271.12,271.50):
            yield night,ra,dec,.193,.047
def sql(night,ra,dec,half,height):
    recent=2 if night in (56454,56839) else 1
    return ('SELECT id,ra,dec,mjd,raerr,decerr,ndet,nphot,deltamjd,flags,fwhm,asemi,bsemi,rmag,rerr,imag,ierr,zmag,zerr,gmag,gerr'
        ' FROM ext.nsc_dr2 WHERE '+cone(ra,dec,half+.01,'ra','dec')+
        f' AND ra BETWEEN {ra-half:.6f} AND {ra+half:.6f} AND dec BETWEEN {dec-height:.6f} AND {dec+height:.6f}'
        f' AND mjd BETWEEN {night:.2f} AND {night+recent:.2f} AND deltamjd<0.35')
def fetch(last=14):
    for j,q in enumerate(boxes()):
        if j>=last or (ROOT/'halt').exists() or (target/'stop').exists():return
        s=sql(*q)
        cached=file(s).exists()
        try:
            a=get(s)
            print(j,q,len(a),sum(a.ndet>1),flush=True)
            if not cached:time.sleep(94)
        except (ValueError,requests.RequestException) as exc:
            print(str(exc)[:190],flush=True)
            return
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--last',type=int,default=14)
    fetch(p.parse_args().last)
