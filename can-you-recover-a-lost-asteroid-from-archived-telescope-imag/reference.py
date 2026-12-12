from pixels import *

def reference(h):
    field=f"{int(h['field']):06d}"; band=h['filtercode']; c=f"{int(h['ccdid']):02d}"; q=h['qid']; fn=f'ztf_{field}_{band}_c{c}_q{q}_refimg.fits'
    url=f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/ref/{field[:3]}/field{field}/{band}/ccd{c}/q{q}/{fn}'
    b=get(url,dict(center='%.8f,%.8f'%(h['ra'],h['dec']),size='180arcsec',gzip='false'),h['filefracday']+'.ref.fits')
    with fits.open(io.BytesIO(b)) as f: return f[0].data.astype(float),f[0].header
if __name__=='__main__':
    for arg in sys.argv[1:]:
        t,side,indices=arg.split(':'); hits=frames(t,side)
        for i in map(int,indices.split(',')):
            h=hits[i]
            try:
                im,hdr=fetch(h); ref,rhdr=reference(h);print(t,i,ref.shape,rhdr.get('MAGZP'),rhdr.get('SEEING'),flush=True)
            except Exception as e: print(t,i,repr(e),flush=True)
            time.sleep(1)
