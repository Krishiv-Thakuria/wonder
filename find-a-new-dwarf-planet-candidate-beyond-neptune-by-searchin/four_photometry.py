"""Calibrate the held-out image with uncrowded field sources from its exposure."""
from four_common import *
from survey_api import nsc
from pixels import mad
import io
def stars(w,n):
    path=w/f'field-{n}.csv'
    if path.exists():return pd.read_csv(path)
    t=pd.read_csv(w/'common.csv')
    z=t[t.expnum==n]
    test=' or '.join(f'q3c_radial_query(ra,dec,{x.ra0:.8f},{x.dec0:.8f},0.037)' for x in z.itertuples())
    assert n==601765
    sql=f"""select ra,dec,mjd,mag_auto,magerr_auto,flags,asemi,bsemi,fwhm,class_star,ccdnum,exposure,filter
           from nsc_dr2.meas where mjd between 57740.0458 and 57740.0460 and ({test})
           and mag_auto between 17 and 23.7 and flags<=3"""
    raw=nsc(' '.join(sql.split()),timeout=250)
    assert raw.startswith(b'ra,dec,mjd,') and raw.endswith(b'\n')
    a=pd.read_csv(io.BytesIO(raw))
    print('field',len(a),a.exposure.value_counts().to_dict(),flush=True)
    a=a[a.exposure==z.exposure.iloc[0]]
    if len(a):a.to_csv(path,index=False)
    return a
saved=Path('measurements')
def extract(w,n):
    s=stars(w,n)
    s=s[(s['flags']==0)&(s.fwhm.between(.64,1.13))&(s.bsemi>.75*s.asemi)&(s.mag_auto.between(18.,23.1))&(s.class_star>.8)].copy()
    rows=[]
    patches=[]
    for name in sorted(w.glob(f'045-*/stars-{n}.fits')):
        ref=name.parent.name
        with fits.open(name) as hd:
            hdr=hd[0].header
            data=hd[0].data
            proj=WCS(hdr,naxis=2)
            coords=proj.all_world2pix(s[['ra','dec']].to_numpy(),0,quiet=True)
            ok=np.min(np.hstack([coords,np.array(data.shape)[::-1]-coords]),axis=1)>16
            sub=s[ok].copy()
            sub['ref']=ref
            sub['chip']=hdr['EXTNAME']
            sub['x'],sub['y']=coords[ok].T
            for r in sub.itertuples():
                x,y=np.rint([r.x,r.y]).astype(int)
                a=data[y-10:y+11,x-10:x+11]
                if a.shape!=(21,21) or not np.all(np.isfinite(a)):continue
                patches.append(a.ravel())
                rows.append(r._asdict())
    table=pd.DataFrame(rows)
    table.to_csv(saved/'mixed-stars.csv',index=False)
    np.savez_compressed(saved/'mixed-stars.npz',images=np.stack(patches))
    print('samples',table.groupby('ref').size().to_dict(),flush=True)
def check(n=601765):
    table=pd.read_csv(saved/'mixed-stars.csv')
    with np.load(saved/'mixed-stars.npz') as f:images=f['images']
    assert len(images)==len(table)
    for ref,d in table.groupby('ref'):
        file=saved/f'y4-{n}-{ref}.npz'
        if not file.exists():raise FileNotFoundError(file)
        with np.load(file) as x:
            p,k,sky=x['grid'],x['k'],float(x['sky'])
            unit=k/norm(k)[:,None]
            noise=x['noise']
            sh=x['center']
        response=images[d.index].astype(float)@unit.T/sky
        # A cropped star is centered to the nearest pixel. Allow a small
        # grid for fractional centers, variation in the WCS and the PSF.
        best=response[:,norm(p)<.55].max(axis=1)
        assert len(d)>5
        M=d.mag_auto.to_numpy()
        sn22=best*10**(.4*(M-22.))
        gain=np.median(sn22)
        rng=np.random.default_rng(851)
        idx=rng.choice(np.flatnonzero(norm(p)<.88),len(noise))
        print('ref',ref,'stars',len(d),'S/N at r=22',round(gain,2),'MAD',round(mad(sn22),2),'target max',round(max(sh@unit.T/sky),3))
        for mag in [None,22.,23.,24.]:
            flux=gain*10**(.4*(22.-mag)) if mag else 0.
            scores=(noise+flux*sky*unit[idx])@unit.T/sky
            exact=(scores.max(axis=1)>5.)&(norm(p[idx]-p[scores.argmax(axis=1)])<.4)
            print('  r',mag,'found',sum(exact),'of',len(exact),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    arg=p.parse_args()
    if arg.freeze:extract(folder(8950)/'045',601765)
    check()
