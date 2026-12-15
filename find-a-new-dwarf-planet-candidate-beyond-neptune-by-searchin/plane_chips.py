"""Find a detector at a predicted position in calibrated DECam observations."""
from plane_sia import *
from astropy.time import Time
from types import SimpleNamespace
from decam import retrieve
import re,os,subprocess


def find_archive(w,r):
    p=w/f'region-{r.expnum}.json'
    fields=['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename','md5sum','proposal','instrument']
    if not p.exists():
        search=[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],
                ['ra_center',r.ra-.65,r.ra+.65],['dec_center',r.dec-.65,r.dec+.65],
                ['exposure',r.exptime-1.,r.exptime+1.]]
        u=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/',params={'limit':15000},
               json={'outfields':fields,'search':search},timeout=(25,150))
        u.raise_for_status()
        if not isinstance(u.json(),list) or len(u.json())>=15000:raise ValueError('check exposure list')
        p.write_bytes(u.content)
    import json
    data=json.loads(p.read_text())[1:]
    for item in sorted(data,key=lambda y: r.exposure+'.fits.fz' not in y['archive_filename']):
        name=item['archive_filename'].split('/')[-1]
        if not re.fullmatch(r'c4d_[A-Za-z0-9_]+\.fits\.fz',name) or not re.fullmatch(r'[0-9a-f]{32}',item['md5sum']):continue
        if not name.startswith(r.exposure[:11]):continue
        time_mjd=Time(item['dateobs_center'].rstrip('Z')).mjd
        if min(abs(time_mjd-r.mjd),abs(time_mjd-r.mid))>.00013:continue
        print('matched',name,item['md5sum'],flush=True)
        return SimpleNamespace(id=name,md5sum=item['md5sum'],pred_ra=r.ra0,pred_dec=r.dec0)
    print('no matching image',r.expnum,len(data),flush=True)


def run(count,live):
    for k in range(count):
        for name in labels:
            if (ROOT/'halt').exists():return
            w=folder/name
            r=list(select(name).itertuples())[k]
            print('predicted',name,r.expnum,r.ra0,r.dec0,flush=True)
            try:
                q=find_archive(w,r)
                if q is not None and live:
                    root=Path(os.environ.get('BASE','.'))
                    size=int(subprocess.check_output(['du','-sk',str(root)]).split()[0])*1024
                    if size>18_230_000_000:return
                    temp=w/(q.id+'.partial')
                    # One mosaic at a time. Keep the selected chip and archive record.
                    retrieve(q,timeout=450,folder=w)
            except Exception as e:
                print(type(e).__name__,str(e)[:135],flush=True)
                if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(28)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--count',type=int,default=1)
    a=p.parse_args()
    run(a.count,a.live)
