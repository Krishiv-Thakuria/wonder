"""Compare the orbital pole against DEEP VI and GCT and test JPL fields."""
from b1_archive import folder,model
from b1_orbit import solve,elements
from conventions import fetch
from identify import ident
import pandas as pd,numpy as np
import requests,time,argparse,io


def catalogs(f):
    url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/167/136&-out.all&-out.max=10000'
    path=folder/'deep-viz-3.txt'
    if not path.exists():
        r=requests.get(url,timeout=80)
        r.raise_for_status()
        if 'J/AJ/167/136/table2' not in r.text:raise ValueError('missing orbital table')
        path.write_bytes(r.content)
    data=[r for r in path.read_text().splitlines() if r and not r.startswith('#')]
    deep=pd.read_csv(io.StringIO('\n'.join([data[0]]+data[3:])),sep='\t')
    assert len(deep)==110 and deep.DEEP.nunique()==110
    gct=pd.read_csv(fetch('catalog.csv')).rename(columns={'id':'DEEP','node_deg':'lan','i_deg':'i','a_au':'a'})
    el=elements(f.state)
    print('solution',el)
    for label,x in [('DEEP',deep),('GCT',gct)]:
        i=np.radians(x.i)
        j=np.radians(el['inc'])
        d=np.radians(x.lan-el['node'])
        cos=np.cos(i)*np.cos(j)+np.sin(i)*np.sin(j)*np.cos(d)
        x['angle']=np.degrees(np.arccos(np.clip(cos,-1,1)))
        print(label,len(x),'available',x.angle.notna().sum(),'nearest orbital planes in degrees')
        print(x.nsmallest(3,'angle')[['DEEP','angle','a','e','i','lan']].round(5).to_string(index=False))


def check(x):
    for year in [2018,2019,2021,2017,2020]:
        d=x[x.year==year]
        if d.empty:continue
        r=d.iloc[0]
        for kind in ['a','c']:
            try:
                b=ident('b1-'+str(year),r.mjd,'W84',r.ra,r.dec,width=.07,kind=kind)
                print(year,kind,b.get('n_second_pass'),str(b.get('data_second_pass'))[:350],flush=True)
            except Exception as e:
                print(year,kind,'unavailable',str(e)[:100],flush=True)
                time.sleep(20)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jpl',action='store_true')
    a=p.parse_args()
    folder.mkdir(exist_ok=True,parents=True)
    x=pd.read_csv('measurements/b1_extended.csv')
    y=pd.read_csv('measurements/b1_2018.csv')
    d=pd.concat([x,y],ignore_index=True)
    catalogs(solve(d,model()))
    if a.jpl:check(d)
