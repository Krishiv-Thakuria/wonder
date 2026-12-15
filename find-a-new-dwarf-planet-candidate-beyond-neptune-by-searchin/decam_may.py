"""Measure the pre-discovery corridor a month before the June 2013 arc."""
from decam_blends import *
from sky import lonlat
from survey_api import nsc,write
def curve(d,verbose=True):
    x=arc(d)
    grid=np.arange(36,57,.04)
    speed=np.linspace(-1,1,41)[:,None]*np.sqrt(2*SYSTEM/grid)
    st,c,rms=x.profile(grid,speed)
    mask=negative(st)
    st,c,rms=st[mask],c[mask],rms[mask]
    r=norm(st[:,:3])
    if verbose:
        for i in range(37,56,2):
            a=(r>=i)&(r<i+2)
            print('distance',i,i+2,'best rms',round(rms[a].min(),5),'delta chi-square',round((c[a].min()-c.min()),4))
    exp=pd.read_csv(saved/'windows.csv').query('night==56417').copy()
    t=exp.mid.to_numpy()
    obs=observer(t,'W84')
    rays=predict(st,tdb(t)-x.epoch,obs)[0]
    for i,m in enumerate(t):
        ra,dec=lonlat(rays[:,i])
        exp.loc[exp.mid==m,['rmin','rmax','dmin','dmax']]=[ra.min(),ra.max(),dec.min(),dec.max()]
    if verbose:print(exp[['expnum','rmin','rmax','dmin','dmax']].to_string(index=False),flush=True)
    return exp,st,rays,x.epoch
def fields(exp):
    lo,hi=exp.rmin.min(),exp.rmax.max()
    a,b=exp.dmin.min(),exp.dmax.max()
    yield (lo+hi)/2,(a+b)/2,.5*np.hypot((hi-lo)*np.cos(np.deg2rad(a)),b-a)+.0015
def ask(exp):
    out=target/'may'
    out.mkdir(parents=True,exist_ok=True)
    for i,(ra,dec,radius) in enumerate(fields(exp)):
        f=out/f'cone{i}.csv.gz'
        if f.exists():continue
        if (ROOT/'halt').exists() or (target/'stop').exists():return
        sql=f"""select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,flags,asemi,bsemi,fwhm,class_star,ccdnum,measid,objectid,exposure,filter
        from nsc_dr2.meas where q3c_radial_query(ra,dec,{ra:.7f},{dec:.7f},{radius:.7f})
        and mjd between 56417.329 and 56417.334 limit 45000"""
        print(i,sql,flush=True)
        t=nsc(sql,timeout=220)
        if not t.startswith(b'mjd,ra,dec,') or t.count(b'\n')>=45000:raise ValueError(t[:120])
        write(f,t)
        print('rows',t.count(b'\n')-1,flush=True)
        if i+1<len(list(fields(exp))):time.sleep(92)
if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--live',action='store_true')
    d=verify()
    a,s,y,e=curve(d)
    if args.parse_args().live:ask(a)
