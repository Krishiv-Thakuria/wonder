"""Reproduce the primary three-epoch and supplementary four-epoch image tests locally."""
from k2_motion_test import *
import shutil
bundle=alias/'earth'
numbers=[547328,547329,547330,547331]
def freeze():
    bundle.mkdir(exist_ok=True)
    f,axis,center=frames(numbers)
    records=[]
    for i,a in enumerate(f):
        im=a.im.astype('f4')
        assert np.array_equal(im.astype(float),a.im)
        assert np.max(a.src)<256
        np.savez_compressed(bundle/f'{a.n}.npz',im=im,src=a.src.astype('u1'),mask=a.mask,
                magzero=a.magzero,exptime=a.exptime,loc=a.loc,axis=axis,
                sigmas=np.array(sorted(a.sigmas.items())))
        for c in chips(a.n):
            if c.chip not in a.sigmas:continue
            h=c.h
            records.append(dict(expnum=a.n,ccd=c.chip,mjd=h['MJD'],fwhm=h['FWHM'],magzero=a.magzero,
                        md5=h['ARCHIVE'],full_md5_verified=h.get('MD5OK',a.n!=547328),
                        hdu_checksum=h['CHECKSTR'],sha256=h['SHA256']))
    pd.DataFrame(records).to_csv(bundle/'provenance.csv',index=False)
    for j in [3,4]:
        shutil.copyfile(earthdir/f'injections-{j}.csv',bundle/f'injections-{j}.csv')
def packet(n):
    with np.load(bundle/f'{n}.npz',allow_pickle=False) as a:
        return SimpleNamespace(im=a['im'].astype(float),mask=a['mask'],src=a['src'].astype(int),
                 n=n,loc=a['loc'],magzero=float(a['magzero']),exptime=float(a['exptime']),
                 sigmas={int(k):float(v) for k,v in a['sigmas']})
def replay():
    for j in [3,4]:
        seq=numbers[-j:]
        print('primary' if j==3 else 'supplementary, archive MD5 failed for 547328',flush=True)
        a=run_test(seq,prepared=[packet(n) for n in seq])
        expected=pd.read_csv(bundle/f'injections-{j}.csv')
        assert list(a)==list(expected)
        assert np.allclose(a.to_numpy(),expected.to_numpy(),equal_nan=True,atol=1.e-5,rtol=1.e-5)
        print('reproduced',j,flush=True)
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay()
