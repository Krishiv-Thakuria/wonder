"""Measure individual DECam images at predictions fixed by five catalog dates."""
from plane_chips import *
from decam_measure import measure
from astropy.io import fits


def photometry(label,k):
    w=folder/label
    r=list(select(label).itertuples())[k]
    q=find_archive(w,r)
    if q is None:return
    path=w/(q.id+'.target.fits')
    if not path.exists():return
    h=fits.getheader(path)
    # Some detector extensions inherit EXPNUM from the mosaic primary.
    assert q.id.startswith(r.exposure[:17])
    if 'EXPNUM' in h:assert int(h['EXPNUM'])==r.expnum
    q.mjd=r.mid
    q.band=r.filter
    q.exposure=r.exptime
    q.sigmax=r.sigma
    print('testing',label,r.expnum,'uncertainty',r.sigma,'date',r.mid,flush=True)
    result=measure(q,filename=path)
    print('flux',result['flux'],'sn',result['sn'],'controls',result['exceed'],result['controls'],flush=True)
    pd.DataFrame([result]).to_csv(w/f'pixel-{int(r.expnum)}.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('index',type=int)
    p.add_argument('rank',type=int,default=0,nargs='?')
    a=p.parse_args()
    photometry(labels[a.index],a.rank)
