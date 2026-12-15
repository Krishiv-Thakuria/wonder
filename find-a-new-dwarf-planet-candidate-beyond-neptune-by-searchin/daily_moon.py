"""Check the brightest new isolated track against a Uranian satellite."""
from daily_resolve import *
from sky import planet,observer,elements
import requests

def horizons(d,station='R17'):
    q=dict(format='json',COMMAND="'704'",CENTER=f"'{station}@399'",EPHEM_TYPE='OBSERVER',
           OBJ_DATA='NO',TLIST="'"+','.join('%.9f'%(x+2400000.5) for x in d.mjd)+"'",
           TLIST_TYPE='JD',TIME_TYPE='UT',ANG_FORMAT='DEG',QUANTITIES="'1,9'",EXTRA_PREC='YES',
           CSV_FORMAT='YES',TIME_DIGITS='FRACSEC')
    reply=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=q,timeout=(25,100))
    reply.raise_for_status()
    s=reply.json()['result']
    if '$$SOE' not in s:raise ValueError(s[:450])
    print(next(v for v in s.splitlines() if 'Target body name' in v))
    print(next(v for v in s.splitlines() if 'Center-site name' in v))
    assert 'Oberon' in s and '$$SOE' in s
    table=s.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    values=np.array([[float(v) for v in row.split(',')[3:5]] for row in table])
    assert len(values)==len(d)
    return values


def groups(label):
    b=np.fromfile(root/'added.bin',dtype=dtype)
    a=pd.DataFrame(b[np.char.strip(b['name'])==label.encode('ascii')])
    for k in ('name','code','band'):a[k]=a[k].str.decode('ascii').str.strip()
    return a.sort_values('mjd')
def run(freeze):
    if freeze:
        d=groups('A11L2ve')
        d[['jplra','jpldec']]=horizons(d)
        b=groups('RL025KY')
    else:
        d=pd.read_csv(dest/'atlas-oberon.csv')
        b=pd.read_csv(dest/'rubin-turn.csv')
    t=tdb(d.mjd.to_numpy())
    o=observer(d.mjd.to_numpy(),'R17')
    u=planet(t,7)-o
    for _ in range(3):u=planet(t-norm(u)/C,7)-o
    v=vec(d.ra,d.dec)
    offset=AS*norm(v-unit(u))
    diff=AS*norm(v-vec(d.jplra,d.jpldec))
    print('A11L2ve Uranus separation',offset.round(4),'Oberon',diff.round(4),'rms',np.sqrt(np.mean(diff**2)))
    for r in [3.,40.,100.]:
        f=Fit(b.mjd,b.code,b.ra,b.dec,.13)
        f.solve(f.initial(r))
        e=elements(f.state)
        print('RL025KY',len(b),'days',np.ptp(b.mjd),'start',r,'RMS',f.rms,'r',e['r'],'a',e['a'],'q',e['q'],flush=True)
    if freeze:
        d.to_csv(dest/'atlas-oberon.csv',index=False)
        b.to_csv(dest/'rubin-turn.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    run(p.parse_args().freeze)
