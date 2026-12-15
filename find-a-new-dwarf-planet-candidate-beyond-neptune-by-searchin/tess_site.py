"""Supply the geocentric TESS position to the trial and confirmation paths."""
from tess_path import *
from scipy.interpolate import CubicSpline
import pandas as pd
saved=Path('measurements')


def trajectory(name,live=False):
    s,t=({**cases,'sector18':(18,58803.),'sector17':(17,58776.),'sector44':(44,59511.)})[name]
    p=saved/f'tess-{s}-vectors.csv'
    if live:
        a=int(t-20)+2400000.5
        b=int(t+20)+2400000.5
        values={'COMMAND':'-95','CENTER':'500@399','START_TIME':f'JD{a}','STOP_TIME':f'JD{b}',
                'STEP_SIZE':'2 h','EPHEM_TYPE':'VECTORS','REF_PLANE':'FRAME','REF_SYSTEM':'ICRF',
                'OUT_UNITS':'AU-D','VEC_CORR':'NONE','VEC_TABLE':'1','CSV_FORMAT':'YES','TIME_TYPE':'TDB'}
        u='https://ssd.jpl.nasa.gov/api/horizons.api'
        q=requests.get(u,params={'format':'json',**{k:"'"+v+"'" for k,v in values.items()}},timeout=(30,120))
        q.raise_for_status()
        text=q.json()['result']
        if '$$SOE' not in text:raise ValueError(text[-400:])
        assert 'TESS' in text and 'Earth (399)' in text and 'ICRF' in text
        rows=[]
        for line in text.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines():
            a=line.split(',')
            rows.append([float(a[0])-2400000.5,*map(float,a[2:5])])
        tab=pd.DataFrame(rows,columns=['tdb','x','y','z'])
        assert len(tab)==481 and np.all(norm(tab[['x','y','z']].values)<.004)
        tab.to_csv(p,index=False)
    data=pd.read_csv(p)
    return CubicSpline(data.tdb.values,data[['x','y','z']].values,extrapolate=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='+',choices=list(cases)+['sector18','sector17','sector44'])
    for name in p.parse_args().names:
        if paused():break
        g=trajectory(name,True)
        print(name,len(g.x),norm(g(g.x)).min(),norm(g(g.x)).max(),flush=True)
        time.sleep(10)
