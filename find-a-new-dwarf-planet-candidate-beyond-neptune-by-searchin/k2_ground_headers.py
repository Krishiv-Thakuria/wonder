"""Save the NOIRLab primary photometric metadata alongside the verified W84 strips."""
from k2_ground import *
def store(path):
    with path.open('rb') as f:
        h,raw,n=header(f)
    assert h['SIMPLE'] and n==0
    key=int(h['EXPNUM'])
    d=earthdir/str(key)
    d.mkdir(exist_ok=True)
    cols=['EXPNUM','MJD-OBS','EXPTIME','FILTER','MAGZERO','MAGZPT','MAGZSIG','MAGZERR','PHOTFLAG','FWHM','AIRMASS']
    b={k:h[k] for k in cols if k in h}
    b['sha256']=hashlib.sha256(raw).hexdigest()
    b['archive']=path.name.split('.')[0]
    (d/'primary.json').write_text(json.dumps(b,sort_keys=True,indent=2))
    print(key,b.get('MAGZERO'),time.ctime(),flush=True)
def watch(minutes=155):
    finish=time.monotonic()+60*minutes
    seen=set()
    while not stop() and time.monotonic()<finish:
        for path in earthdir.glob('*.mosaic.part'):
            if path in seen or not path.exists():continue
            try:
                if path.stat().st_size<400000:continue
                store(path)
                seen.add(path)
            except FileNotFoundError:continue
        if len(seen)>=7:return
        time.sleep(6)
if __name__=='__main__':watch()
