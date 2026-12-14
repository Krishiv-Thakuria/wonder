"""Test the brightest apparent long-period orbit against asteroid (496641)."""
from pathlib import Path
import argparse,requests
import numpy as np,pandas as pd
from sky import AS,vec,norm,elements
from orbit import Fit
from bridge_audit import cosmos
from bridge_images import sample
from known import intersections
from season_identify import lookup,hits,ROOT

case='056-92232-89864'
source='93654_25919'


def query(r):
    p=cosmos/'horizons-496641.txt'
    if not p.exists():
        # Request ICRF astrometric coordinates for the same station and
        # exposure midpoint, plus two points half an hour either side.
        dt=r.mjd+2400000.5
        q=dict(format='json',COMMAND="'496641;'",CENTER="'W84@399'",EPHEM_TYPE='OBSERVER',
               OBJ_DATA='NO',TLIST="'"+','.join('%.9f'%(dt+z/48.) for z in [-1,0,1])+"'",
               TLIST_TYPE='JD',TIME_TYPE='UT',ANG_FORMAT='DEG',QUANTITIES="'1,9'",EXTRA_PREC='YES',
               CSV_FORMAT='YES',TIME_DIGITS='FRACSEC')
        a=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=q,timeout=(25,105))
        a.raise_for_status()
        reply=a.json()
        if 'error' in reply:raise ValueError(reply['error'][:230])
        if '$$SOE' not in reply['result']:raise ValueError(reply['result'][:200])
        p.write_text(reply['result'])
    data=p.read_text()
    print(next(v for v in data.splitlines() if 'Target body name' in v))
    print(next(v for v in data.splitlines() if 'Center-site name' in v))
    table=data.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    print(*table,sep='\n')
    values=np.array([[float(v) for v in row.split(',')[3:5]] for row in table])
    v=vec(*values.T)
    print('JPL offset',AS*norm(v[1]-vec(r.ra,r.dec)),'motion per hour',AS*norm(v[0]-v[2]))


def run(live,itf):
    if sample.exists():
        a=pd.read_csv(sample)
        d=a[a.path==case]
        t=d.epoch.iloc[0]
        st=d.iloc[0][['x','y','z','vx','vy','vz']].values.astype(float)
    else:
        d=pd.read_csv(cosmos/(case+'.csv'))
        b=np.load(cosmos/(case+'.npz'))
        t=float(b['epoch'])
        st=b['state']
    d=d.sort_values('mjd').reset_index(drop=True)
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.20,epoch=t).solve(st)
    r=d[d.id==source].iloc[0]
    rd=f.predict(r.mjd+np.array([-.5,.5])/24,'W84')[0]
    print('fit',elements(f.state),'rms',f.rms,'motion per hour',AS*norm(vec(*rd[0])-vec(*rd[1])),flush=True)
    if itf:
        a=intersections(f.state,t)
        print('intersections',len(a),a.head(10))
        from sky import rows
        raw=rows()
        b=raw[(raw['mjd']>57395)&(raw['mjd']<57398)]
        b=b[np.char.strip(b['name'])==b'H454919']
        if len(b)>1:
            b=np.sort(b,order='mjd')
            v=vec(b['ra'],b['dec'])
            print('whole nearby group',len(b),'speed',AS*norm(v[-1]-v[0])/(np.ptp(b['mjd'])*24))
    if not live and Path('measurements/horizons496641.csv').exists():
        ref=pd.read_csv('measurements/horizons496641.csv')
        assert abs(ref.mjd.iloc[1]-r.mjd)<1.e-7
        v=vec(ref.ra,ref.dec)
        print('saved JPL offset',AS*norm(v[1]-vec(r.ra,r.dec)),
              'motion per hour',AS*norm(v[0]-v[2]))
    if live:
        cosmos.mkdir(exist_ok=True,parents=True)
        query(r)
        folder=ROOT/'skybot'
        folder.mkdir(exist_ok=True)
        lookup(r,folder)
        print('SkyBoT',hits(d,folder))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--itf',action='store_true')
    a=p.parse_args()
    run(a.live,a.itf)
