"""Reproduce three foreground assignments with all shared alerts excluded."""
from rubin_foreground import *
from pathlib import Path

packet=Path('measurements/rubin-fast')
cases=[(824,118530),(776,118152),(635,133904)]

def freeze():
    packet.mkdir(exist_ok=True)
    a=prepare()
    z=pd.read_csv(folder/'results.csv').set_index('trial')
    for trial,k in cases:
        # 118152 uses the separate first-two-nights profile described in the README.
        path=folder/'118152-mb.csv' if k==118152 else folder/'fg'/f'{k}.csv'
        q=pd.read_csv(path)
        q.drop(columns='mjd').to_csv(packet/f'near-{trial}.csv',index=False)
        idx=list(map(int,z.loc[trial,'idx'].split()))
        a.iloc[idx][['measurement_id','ra','dec','band','mjd','V','sig']].rename(
            columns={'mjd':'utc'}).to_csv(packet/f'far-{trial}.csv',index=False)
    z.loc[[k[0] for k in cases]].drop(columns='idx').to_csv(packet/'screen.csv')

def replay():
    z=pd.read_csv(packet/'screen.csv').set_index('trial')
    for trial,_ in cases:
        q=pd.read_csv(packet/f'near-{trial}.csv')
        y=pd.read_csv(packet/f'far-{trial}.csv')
        r=z.loc[trial]
        state=r[statecols].to_numpy(float)
        pred=predict(state[None],tdb(y.utc.to_numpy())-r.epoch,observer(y.utc.to_numpy(),'X05'))[0][0]
        rms=np.sqrt(np.mean((AS*norm(pred-vec(y.ra,y.dec)))**2))
        assert abs(rms-r.rms)<.0001 and abs(elements(state)['r']-r.r)<.0001
        used=q.measurement_id.isin(y.measurement_id)
        assert used.sum()==(2 if trial==635 else 1)
        fit=solve(q[~used])
        arcs=check(fit,q[used])
        el=elements(fit.state)
        print('trial',trial,'original distance',round(r.r,2),'RMS',round(rms,4),'V proxy H',round(r.H,2))
        print('separate fit',len(q)-used.sum(),'nights',q[~used].utc.astype(int).nunique(),
              'r',round(el['r'],3),'e',round(el['e'],3),'RMS',round(fit.rms,4))
        print('held out',q[used].measurement_id.tolist(),'arcsec',arcs.round(4))
        assert fit.rms<.12 and el['r']<3.5 and el['e']<.5 and max(arcs)<.35

if __name__=='__main__':replay()
