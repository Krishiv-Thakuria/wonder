"""Assess the two Galactic field 52 solutions sharing four of five nights."""
from galactic_case import folder,cols,Fit,AS,norm,vec,elements,np,pd
from season_identify import lookup,hits
from pathlib import Path
import argparse,time

labels=['052-6678-8944','052-6679-8944']
dest=folder/'repeat52'


def report(live):
    if live:
        dest.mkdir(exist_ok=True)
        frames=[]
        for label in labels:
            state=np.load(folder/(label+'.npz'))
            x=pd.read_csv(folder/(label+'.csv'))
            frames.append(x.assign(epoch=float(state['epoch']),**dict(zip(cols,state['state']))))
        d=pd.concat(frames,ignore_index=True).drop_duplicates('id').sort_values('mjd').reset_index(drop=True)
        d.to_csv(dest/'plane52.csv',index=False)
    else:d=pd.read_csv('measurements/plane52.csv')
    assert len(d)==6 and d.mjd.astype(int).nunique()==5
    t=d.mjd.values[:2]
    observed=AS*norm(np.diff(vec(d.ra,d.dec)[:2],axis=0)[0])
    for j in (0,1):
        a=d.drop(index=1-j)
        f=Fit(a.mjd.values,'W84',a.ra.values,a.dec.values,.20,epoch=d.epoch.iloc[j]).solve(d.iloc[j][cols].to_numpy(dtype=float))
        xy=f.predict(t,'W84')[0]
        pred=AS*norm(np.diff(vec(*xy.T),axis=0)[0])
        scale=24*np.ptp(t)
        print('r',elements(f.state)['r'],'rms',f.rms,'seconds',3600*scale,'observed',observed,'predicted',pred,
              'speed',observed/scale,'model',pred/scale,flush=True)
    if live:
        for r in d.iloc[:2].itertuples():
            try:print(lookup(r,dest)[:450],flush=True)
            except Exception as e:print(str(e)[:120])
            time.sleep(21)
        z=pd.DataFrame(hits(d.iloc[:2],dest))
        if len(z):z.to_csv(dest/'plane52-skybot.csv',index=False)
    else:z=pd.read_csv('measurements/plane52-skybot.csv')
    print(z.to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    report(p.parse_args().live)
