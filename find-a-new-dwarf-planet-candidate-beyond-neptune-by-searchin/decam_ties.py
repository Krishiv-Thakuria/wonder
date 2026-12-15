"""Preserve pixel-to-sky transformations for exact calibration of held-out visits."""
from decam_fixed import *
def headers(raw,directory=bundle):
    d=pd.read_csv(directory/'detectors.csv')
    wcs={}
    with fits.open(raw,memmap=False) as hd:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            for chip in d.chip.unique():
                w=WCS(hd[chip].header,naxis=2)
                wcs[chip]=w.to_header(relax=True).tostring(sep='\n',padding=False)
    (directory/'wcs.json').write_text(json.dumps(wcs))
def calibrate(q,directory,stars):
    ws={k:WCS(fits.Header.fromstring(v,sep='\n'),naxis=2) for k,v in json.loads((directory/'wcs.json').read_text()).items()}
    rows=[]
    t=pd.read_csv(directory/'exposure.csv').iloc[0]
    for chip,h in q.groupby('chip'):
        w=ws[chip]
        rd=w.all_pix2world(np.c_[h.x+h.x0,h.y+h.y0],0)
        miss=AS*norm(vec(*rd.T)-vec(h.ra,h.dec))
        assert max(miss)<.001
    with np.load(directory/'chips.npz') as images:
        for r in candidates(q).itertuples():
            x=images[str(r.trial)].astype(float)
            a=x-np.nanmedian(x)
            y,z=np.indices(x.shape)
            sigma=t.fwhm/.263/2.355
            s=gaussian_filter(a,sigma)-gaussian_filter(a,4.5*sigma)
            dist=np.hypot(z-r.x,y-r.y)
            region=(dist>10)&(dist<35)
            h=(s-np.median(s[region]))/mad(s[region])
            w=ws[r.chip]
            ref=stars[(stars.deltamjd>90.)&(stars.ndet>=3)&(norm(vec(stars.ra,stars.dec)-vec(r.ra,r.dec))*AS<13)]
            if not len(ref):continue
            i,j=np.unravel_index(np.argmax(np.where(dist<12,h,-np.inf)),h.shape)
            sky=w.all_pix2world([[j+r.x0,i+r.y0]],0)[0]
            u=norm(vec(*sky)-vec(ref.ra,ref.dec))*AS
            source=ref.iloc[u.argmin()]
            rows.append(dict(trial=r.trial,peak=r.peak0,center=r.center0,response=h[i,j],offset=dist[i,j]*.263,
               name=source.id,match=min(u),rmag=source.rmag,n=source.ndet,span=source.deltamjd))
    b=pd.DataFrame(rows)
    print('peak within 3.16 arcsec and nearest long-lived reference')
    print(b.round(3).to_string(index=False))
    return b
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--header',type=Path)
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.header:headers(a.header)
    if a.freeze:
        copyfile(bundle/'wcs.json',saved/'wcs.json')
        y=pd.concat([pd.read_csv(f) for f in sorted(bundle.glob('fixed-*.csv'))]).drop_duplicates('id')
        y.to_csv(saved/'references.csv',index=False)
        copyfile(out/'57845'/'pixel-562034.csv',saved/'pixel-562034.csv')
    if (saved/'chips.npz').exists():calibrate(checks(saved),saved,pd.read_csv(saved/'references.csv'))
