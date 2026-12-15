"""Obtain JWST NIRSpec IFU cubes with HST overlap."""
from fetch import *
from probe import mast
def cubes():
    p=cache/'webb.json'
    if not p.exists():
        p.write_bytes(mast({'obs_collection':['JWST'],'proposal_id':['2418'],'target_name':['2010VW11','2004PF115','2010ER65','2010ET65','2007JF43','2003UY413']}))
    return sorted([(r['target_name'],r['obs_id']) for r in json.loads(p.read_bytes())['data'] if '-o' in r['obs_id'] and r['instrument_name']=='NIRSPEC/IFU'],key=lambda a:a[0]!='2010VW11')
if __name__=='__main__':
    for name,obs in cubes():
        print(name,obs,flush=True)
        url='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/'+obs+'_s3d.fits'
        path=cache/(name+'.fits')
        if path.exists():continue
        tmp=path.with_suffix('.part')
        if subprocess.call(['curl','-fsSL','--max-time','1800','--retry','2','-o',str(tmp),url])==0:
            with tmp.open('rb') as f:assert f.read(6)==b'SIMPLE'
            tmp.rename(path)
        time.sleep(3)
