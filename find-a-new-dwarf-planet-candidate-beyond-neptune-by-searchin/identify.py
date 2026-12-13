"""Screen a field at the measured epoch using JPL SB Identification."""
from astropy.time import Time
from sky import DATA
import requests,time,json

def ident(key,mjd,code,ra,dec,width=.035,kind='a'):
    dest=DATA/f'ident-{key}-{kind}.json'
    if dest.exists(): return json.loads(dest.read_text())
    def fmt(x):
        a,b=divmod(abs(x)*3600,3600)
        b,c=divmod(b,60)
        return ('-' if x<0 else '')+f'{int(a):02d}-{int(b):02d}-{c:06.3f}'
    params={'mpc-code':code,'obs-time':Time(mjd,format='mjd',precision=0).isot,
            'fov-ra-center':fmt(ra/15),'fov-dec-center':fmt(dec),
            'fov-ra-hwidth':width,'fov-dec-hwidth':width,'two-pass':'true',
            'suppress-first-pass':'true','req-elem':'false','sb-kind':kind}
    r=requests.get('https://ssd-api.jpl.nasa.gov/sb_ident.api',params=params,timeout=180)
    if not r.ok: raise ValueError((r.status_code,r.text[:400]))
    body=r.json()
    dest.write_bytes(r.content)
    time.sleep(3)
    return body

if __name__=='__main__':
    for key,mjd,code,ra,dec in [('2026',Time('2026-06-08T03:51:48.975').mjd,'X05',248.90682626821,-14.629795944452),
                              ('2025',60847.148,'X05',248.16367083,-14.03083333),
                              ('2016',57546.38506018,'T14',243.2392131,-8.43210996)]:
        for k in ['a','c']:
            try: print(key,k,str(ident(key,mjd,code,ra,dec,kind=k))[:650],flush=True)
            except Exception as e: print(str(e)[:360],flush=True)
