"""Extract single-band VST positions and predict controls with DE440s."""
from pathlib import Path
from vst_source import *
from sky import C,observer,unit,AS,tdb
from orbit import Gravity
from proximity import state

saved=Path('measurements')
site='X11'
offset={'g':-.45,'r':.31,'i':.58,'z':.70}


def available(r):
    return (base/(r.dp_id.replace(':','_')+'.fits.gz')).exists()


def extract(a,i):
    r=a.loc[i]
    data=download(r)
    code=hashlib.sha256(data).hexdigest()
    parts=[]
    with fits.open(io.BytesIO(data)) as f:
        h=f[0].header
        t=.5*(h['MJD-OBS']+h['MJD-END'])
        assert abs(t-r.mjd)<1.e-5 and h['FILTER']==r['filter']
        for j,c in enumerate(f[1:],1):
            h=c.header
            if not len(c.data):continue
            assert h['TUNIT59'].lower()=='radians'
            b=c.data
            flux=b['Aper_flux_3'].astype(float)
            # Older lists have the nightly APASS calibration without PHOTZP.
            if 'PHOTZP' in h:
                zp,source=h['PHOTZP'],'PHOTZP'
            else:
                h0=f[0].header
                air=.5*(h0['ESO TEL AIRM START']+h0['ESO TEL AIRM END'])
                source=next((k for k in ['ATLASZPT','NIGHTZPT','APASSZPT'] if 18<h.get(k,0)<30),None)
                zp=(h[source] if source else np.nan)-h['EXTINCT']*(air-1)+2.5*np.log10(h0['EXPTIME']/2)
            mag=zp-h['APCOR3']-2.5*np.log10(np.where(flux>0,flux,np.nan))
            err=1.085736*b['Aper_flux_3_err']/np.maximum(1.,flux)
            q=pd.DataFrame(dict(ra=np.rad2deg(b['RA'].astype('f8')),dec=np.rad2deg(b['DEC'].astype('f8')),tile=i,chip=j,
                 cal=source,zp=zp,number=b['Sequence_number'].astype(int),mag=mag,err=err,mjd=t,band=r['filter'][0],V=mag+offset[r['filter'][0]],
                 flag=b['Error_bit_flag'].astype(int),conf=b['Av_conf'].astype(float),cls=b['Classification'].astype(int),
                 ell=b['Ellipticity'].astype(float),shape=b['Statistic'].astype(float),x=b['X_coordinate'].astype(float),y=b['Y_coordinate'].astype(float)))
            parts.append(q)
    z=pd.concat(parts,ignore_index=True)
    z['id']='V'+str(i)+'_'+z.chip.astype(str)+'_'+z.number.astype(str)
    assert z.id.is_unique
    return z,code


def direction(name,t):
    cat=Catalog()
    idx=np.flatnonzero(np.char.find(cat.name,name)>=0).item()
    y=state(cat,idx)
    a,b=min(t.min()-6,cat.t[idx]),max(t.max()+4,cat.t[idx])
    at=Gravity(a,b).integrate(y,cat.t[idx],a,b)
    o=observer(t,site)
    u=tdb(t)
    te=u
    for j in range(4):
        v=at(te)[:,:3]-o
        te=u-norm(v)/C
    return unit(v)


def test(name,ids,live=False):
    a=survey()
    t=a.mjd.values[ids]
    pos=direction(name,t)
    out=[]
    for i,p in zip(ids,pos):
        r=a.iloc[i]
        if not live and not available(r):continue
        b,h=extract(a,i)
        b['sep']=norm(vec(b.ra,b.dec)-p)*AS
        q=b.nsmallest(3,'sep').copy()
        q['name']=name
        q['sha']=h
        q['dp_id']=r.dp_id
        q['pra'],q['pdec']=lonlat(p)
        out.append(q)
        print(name,i,len(b),q[['id','mjd','mag','band','err','sep','flag','conf','cls','ell','shape']].head(2).round(4).to_string(index=False),flush=True)
    return pd.concat(out,ignore_index=True) if out else pd.DataFrame()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    d=pd.concat([test(name,ids,a.live) for name,ids in [('Gonggong',[6727,7973,8975,9266]),('Orcus',[23509])]],ignore_index=True)
    if a.freeze:
        assert len(d)==15
        d.to_csv(saved/'vst-controls.csv',index=False)
