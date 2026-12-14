"""Test a mixed element convention on published orbits distinct from GCT0247.
Use only public ADES positions and the SkyDex CSV. No outside code is run.
"""
from sky import DATA,DAY0,AU,kernel,MU,elements,norm,vec,AS
from orbit import Fit
from astropy.time import Time
import numpy as np,pandas as pd,requests,io,time
from pathlib import Path

base='https://raw.githubusercontent.com/macrogrants/skydex/6ac599713af3ca7301ebd0e47d5ca5fd5fc8eec7/findings/code/gct-archive-407-tnos/'

def fetch(name):
    p=DATA/('comparison-'+name)
    if not p.exists():
        r=requests.get(base+name,timeout=90)
        r.raise_for_status()
        p.write_bytes(r.content)
        time.sleep(4)
    return p

def heliocentric(t,state):
    sol=np.concatenate(kernel()[0,10].compute_and_differentiate(DAY0+t))/AU
    return state-sol

def difference(a,b):return (a-b+180)%360-180

def compare(name,state,t,cat):
    ref=cat.loc[name]
    b=elements(state)
    h=elements(heliocentric(t,state),MU)
    return dict(name=name,epoch=t,da=b['a']-ref.a_au,de=b['e']-ref.e,di=b['inc']-ref.i_deg,
                node_b=difference(b['node'],ref.node_deg),peri_b=difference(b['argperi'],ref.peri_deg),
                node_h=difference(h['node'],ref.node_deg),peri_h=difference(h['argperi'],ref.peri_deg))

def check():
    cat=pd.read_csv(fetch('catalog.csv')).set_index('id')
    rows=[]
    for piece in ['11_part1','15_part1','3_part1','4_part2','4_resend_part1','4_resend_part2',
                  '5_part1','6_part1','7_part1','8_part1']:
        p=fetch('mpc_all_20261210_wave2_part'+piece+'_catalog_objects.psv')
        for x in p.read_text().splitlines():
            if x.startswith(('!','#')) or '|' not in x:continue
            v=[item.strip() for item in x.split('|')]
            if 'trkSub' in v:
                keys=v
                continue
            row=dict(zip(keys,v))
            if row.get('trkSub') in cat.index: rows.append(row)
    d=pd.DataFrame(rows).rename(columns={'trkSub':'name','obsTime':'utc','stn':'code','rmsRA':'sr','rmsDec':'sd'})
    d=d.drop_duplicates(['name','utc','code'])
    for key in ['ra','dec','sr','sd']:d[key]=pd.to_numeric(d[key],errors='coerce')
    d[['sr','sd']]=d[['sr','sd']].fillna(.10)
    d['mjd']=Time(d.utc.values.tolist(),format='isot').mjd
    results=[]
    for name,m in d.groupby('name'):
        if name=='GCT0247' or len(m)<9 or m.mjd.max()-m.mjd.min()<1000: continue
        ref=cat.loc[name]
        t=float(Time(ref.last_obs).mjd)
        if abs(m.mjd.max()-t)>1 or not (15<ref.a_au<110):continue
        f=Fit(m.mjd.values,m.code.values,m.ra.values,m.dec.values,np.maximum(.07,np.hypot(m.sr,m.sd).values/np.sqrt(2)),
              epoch=t,limits=(51000,62000))
        # Initialize at the mean radius implied by the catalog. Convergence
        # and angular discrimination are checked using measurements alone.
        try:
            g=f.solve(f.initial(ref.a_au))
            out=compare(name,g.state,t,cat)
            print(name,len(m),'rms',round(g.rms,3),flush=True)
            if g.rms<.5:results.append(dict(n=len(m),rms=g.rms,**out))
        except (ValueError,np.linalg.LinAlgError):print(name,'failed fit')
    x=pd.DataFrame(results)
    print(x.round(5).to_string(index=False))
    print('median absolute angular residuals (deg)')
    print(x[['node_b','peri_b','node_h','peri_h']].abs().median())
    print('closer in node, peri',sum(abs(x.node_h)<abs(x.node_b)),sum(abs(x.peri_h)<abs(x.peri_b)),'of',len(x))
    x.to_csv(DATA/'conventions.csv',index=False)
    return cat

def target(cat):
    from follow import orbit
    g=orbit()
    state=np.load(DATA/'gct-final.npz')['state']
    t=float(Time(cat.loc['GCT0247','last_obs']).mjd)
    y=g.g.integrate(state,g.epoch,t-3,t+3)([t])[0,:6]
    print('at date',t)
    print('barycentric',elements(y))
    print('heliocentric',elements(heliocentric(t,y),MU))
    print('differences from catalog',compare('GCT0247',y,t,cat))
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--target',action='store_true')
    options=p.parse_args()
    cat=check()
    if options.target:target(cat)
