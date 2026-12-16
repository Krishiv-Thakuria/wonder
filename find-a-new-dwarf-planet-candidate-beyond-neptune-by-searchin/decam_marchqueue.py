"""Checkpointed March 2016 and June 2015 cutouts for the W84 search."""
from decam_marchstrip import *
from decam_mosaiccache import Mosaic
from decam_fp35image import fetch

def run(ids):
    home.mkdir(exist_ok=True)
    d=pd.read_csv(p/'all_visits.csv')
    if 524203 in ids and 524203 not in d.expnum.values:
        v=pd.read_csv('measurements/g5-four/mosaic.csv').set_index('expnum').loc[524203]
        more=dict(expnum=524203,ra=v.ra,dec=v.dec,exptime=v.exposure,exposure=v.file.split('.fits')[0],
                  mjd=v.mid-v.exposure/172800.,mid=v.mid,fwhm=np.nan)
        d=pd.concat([d,pd.DataFrame([more])],ignore_index=True)
    s=pd.read_csv(p/'constrained.csv')
    grid=frame(s[s.delta<14])
    pos=lonlat(grid[0][2])
    d['ra0'],d['dec0']=pos
    x=pd.read_csv(p/'forecast.csv')
    for num in ids:
        march=num>500000
        folder=home if march else p
        target=folder/(f'{num}.npz' if march else f'full-{num}.fits')
        if target.exists():continue
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        r=next(r for r in (d if march else x).itertuples() if r.expnum==num)
        print('start',num,time.ctime(),flush=True)
        for trial in range(3):
            try:
                src=find_archive(folder,r)
                if src is None:raise ValueError('absent archive record')
                m=Mosaic(folder,src.md5sum)
                m.download()
                if march:process(r,grid,get=m.open)
                else:fetch(r,p,get=m.open)
                if not target.exists():raise ValueError('no target cutout')
                m.complete()
                print('saved',num,target.stat().st_size,time.ctime(),flush=True)
                break
            except requests.RequestException as e:
                print('interruption',num,str(e)[:100],time.ctime(),flush=True)
                if getattr(getattr(e,'response',None),'status_code',0) in [401,403,429] or trial==2:return
                time.sleep(90*(trial+1))
        if num!=ids[-1]:time.sleep(120)
if __name__=='__main__':run(list(map(int,sys.argv[1:])))
