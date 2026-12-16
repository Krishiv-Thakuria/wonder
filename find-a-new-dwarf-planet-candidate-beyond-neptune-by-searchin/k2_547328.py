"""Separate sensitivity check for an intact HDU inside a damaged NOIRLab transfer.

The file as a whole failed MD5 twice. Do not label it a verified archive.
"""
from k2_ground import *
from k2_ground_headers import store
import mmap
expected='f268175d2c664a4b923b7ebbd205d34f'
observed='0c0732f340569c11b0960719a7c6a7e4'
def valid(p):
    assert len(p)%2880==0
    s=int(np.frombuffer(p,dtype='>u4').sum(dtype=np.uint64))
    while s>0xffffffff:s=(s&0xffffffff)+(s>>32)
    return s==0xffffffff
def isolate():
    r=metadata().loc[547328]
    assert r.md5sum==expected
    target=Mosaic(earthdir,expected)
    with target.path.open('rb') as stream:
        with mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ) as data:
            assert len(data)==374129280 and hashlib.md5(data).hexdigest()==observed
            a,primary,n=header(stream)
            assert n==0 and a['EXPNUM']==547328 and abs(a['MJD-OBS']+a['EXPTIME']/172800.-r.mid)<.0001
            print('primary',a.get('CHECKSUM'),valid(primary),flush=True)
            assert 'CHECKSUM' in a and valid(primary)
            found=[];bad=[]
            i=data.find(b'XTENSION=')
            while i>=0:
                if i%2880:bad.append(i)
                else:
                    stream.seek(i)
                    b,raw,n=header(stream)
                    if b.get('CCDNUM')==35:
                        assert b['ZIMAGE'] and 'CHECKSUM' in b and 'DATASUM' in b
                        payload=raw+block(stream,n)
                        assert valid(payload)
                        found.append((i,b,payload))
                i=data.find(b'XTENSION=',i+1)
            print('misaligned HDU starts',bad,flush=True)
            assert len(found)==1
            offset,b,payload=found[0]
            assert offset>max(bad)
    with fits.open(io.BytesIO(primary+payload),memmap=False,disable_image_compression=True) as f:
        for k,unit in zip(f,[primary,payload]):
            # Verify the original card bytes. Astropy's verify_checksum
            # serializes a normalized header, which can change padding.
            token=k.header['CHECKSUM'].encode('ascii')
            assert len(token)==16 and unit.count(token)==1
            data=unit.replace(token,b'0'*16,1)
            v=k._compute_checksum(np.frombuffer(data,dtype='ubyte'),np.uint32(0))
            calc=k._char_encode(~v)
            print('HDU',k.name,'raw',token,calc,'DATASUM',k.verify_datasum(),
                  'normalized-header',k.verify_checksum(),flush=True)
            assert k.verify_datasum()==1 and calc==token.decode()
    with fits.open(io.BytesIO(primary+payload),memmap=False) as f:
        ext=f[1]
        w=wcs(ext.header)
        pred=pd.read_csv(lead/'na6'/'decam.csv').set_index('expnum').loc[547328]
        x,y=w.all_world2pix([[pred.ra,pred.dec]],0,quiet=True)[0]
        h1,w1=ext.shape
        print('CCD35',offset,x,y,ext.shape,flush=True)
        assert 0<x<w1 and 0<y<h1
        i,j=int(x.round()),int(y.round())
        part=np.s_[max(0,j-231):min(h1,j+232),max(0,i-231):min(w1,i+232)]
        im=ext.section[part].copy()
        h=w.slice(part).to_header(relax=True)
        for key in ['FWHM','FWHMPSF','MAGZERO','SEEING','SKYBRITE','SKYSIGMA','SATURATE','GAIN']:
            if key in ext.header:h[key]=ext.header[key]
    info=dict(EXPNUM=547328,CCDNUM=35,MJD=r.mid,EXPTIME=a['EXPTIME'],BAND='g',ARCHIVE=expected,
              MD5OK=False,ACTUAL=observed,OFFSET=offset,RAWCHECK='0xffffffff',
              CHECKSTR=b['CHECKSUM'],SHA256=hashlib.sha256(payload).hexdigest())
    for key,val in info.items():h[key]=val
    store(target.path)
    file=earthdir/'547328'/'independent-35.fits'
    if not file.exists():fits.writeto(file,im,h,checksum=True)
    with fits.open(file,memmap=False) as f:
        assert f[0].verify_checksum()==1 and np.array_equal(im,f[0].data,equal_nan=True)
        assert not f[0].header['MD5OK'] and f[0].header['SHA256']==info['SHA256']
    print(file.name,im.shape,info['SHA256'],flush=True)
    return info
if __name__=='__main__':isolate()
