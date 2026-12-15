"""Test apparent slow angular motion against candidate foreground objects."""
from reflex_anu import *
from pathlib import Path
import re,hashlib
def ephemeris(label,t,station="X05",folder=None):
    assert re.fullmatch("[A-Z0-9]{3}",station)
    base=out if folder is None else folder
    prefix="" if station=="X05" else station+"-"
    assert re.fullmatch(r'[0-9]{4} [A-Z]{2}[0-9]*',label)
    file=base/(prefix+label.replace(' ','')+'-'+hashlib.sha256(np.asarray(t).tobytes()).hexdigest()[:12]+'.txt')
    if not file.exists():
        q=dict(format='json',COMMAND=f"'DES={label};'",CENTER=f"'{station}@399'",EPHEM_TYPE='OBSERVER',
           OBJ_DATA='NO',TLIST="'"+','.join('%.9f'%(x+2400000.5) for x in t)+"'",
           TLIST_TYPE='JD',TIME_TYPE='UT',ANG_FORMAT='DEG',QUANTITIES="'1,9,19,20'",EXTRA_PREC='YES',
           CSV_FORMAT='YES',TIME_DIGITS='FRACSEC')
        reply=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=q,timeout=(25,100))
        reply.raise_for_status()
        s=reply.json()['result']
        if '$$SOE' not in s:raise ValueError(s[:280])
        file.write_text(s)
    s=file.read_text()
    print(next(v for v in s.splitlines() if 'Target body name' in v),flush=True)
    print(next(v for v in s.splitlines() if 'Center-site name' in v),flush=True)
    table=s.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    assert len(table)==len(t)
    return np.array([[float(v) for v in row.split(',')[3:5]] for row in table])
def run():
    _,p=tables()
    _,_,d=survey(130,look=False)
    for i,label in [(1,'2021 TW219'),(3,'2005 TH64'),(5,'2026 QO6'),(21,'2012 MK4')]:
        if (ROOT/'halt').exists() or (out/'stop').exists():return
        g=p.loc[i]
        q=d[d.oid==int(g['name'])].copy()
        # Also test all other visits with published nearby alerts without
        # prefiltering for the measured TNO-like motion.
        v=gather(g) if i!=21 else q
        a=pd.concat([v,q],ignore_index=True).drop_duplicates('measurement_id').sort_values('utc')
        t,ix=np.unique(a.utc.to_numpy(),return_inverse=True)
        if len(t)>75:
            t=a[a.oid==int(g['name'])].utc.to_numpy()
            a=a[a.oid==int(g['name'])]
            ix=np.arange(len(t))
        try:
            rd=ephemeris(label,t)
            a[['jplra','jpldec']]=rd[ix]
            a['miss']=AS*norm(vec(*rd[ix].T)-vec(a.ra,a.dec))
            a['anchor']=a.oid==int(g['name'])
            z=a[(a.miss<10)|a.anchor]
            print(i,label,'matches',len(z),flush=True)
            print(z[['utc','measurement_id','V','miss','anchor']].round(4).to_string(index=False)[:600],flush=True)
            z.to_csv(out/f'{i}-inner.csv',index=False)
        except (ValueError,requests.RequestException) as exc:
            print('issue',type(exc).__name__,str(exc)[:180],flush=True)
            if getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):break
        if i!=21:time.sleep(30)
if __name__=='__main__':run()
