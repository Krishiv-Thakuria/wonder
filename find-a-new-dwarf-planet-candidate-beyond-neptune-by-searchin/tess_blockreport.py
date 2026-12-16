"""Summarize held frames for unmodified and simulated TESSCut series."""
from tess_blocks import *
packet=Path('measurements')/'tess-blocks'
def freeze(ids):
    packet.mkdir(exist_ok=True,parents=True)
    data=[]
    for i in ids:
        p=place/str(i)
        a=pd.read_csv(p/'quiet.csv')
        b=pd.read_csv(p/'validation.csv')
        assert set(a.sha)==set(b.sha) and a.sha.nunique()==1
        if (p/'contrast.csv').exists():
            pd.read_csv(p/'contrast.csv').to_csv(packet/f'{i}-contrast.csv',index=False)
        for name in ('quiet','validation','simulated'):
            if (p/(name+'.csv')).exists():
                z=pd.read_csv(p/(name+'.csv'))
                assert set(z.sha)==set(a.sha)
                z.to_csv(packet/f'{i}-{name}.csv.gz',index=False)
        if i<0:ra,dec,sector=point('Sedna')
        else:ra,dec=fields[i];sector=7
        data.append(dict(field=i,ra=ra,dec=dec,sector=sector,sha=a.sha.iat[0]))
    pd.DataFrame(data).to_csv(packet/'fields.csv',index=False)
def verify(p=packet):
    d=pd.read_csv(p/'fields.csv')
    rows=[]
    sims=[]
    for z in d.itertuples():
        i=z.field
        a=pd.read_csv(p/f'{i}-quiet.csv.gz')
        b=pd.read_csv(p/f'{i}-validation.csv.gz')
        assert set(a.sha)==set(b.sha)=={z.sha}
        assert set(a.direction)=={-1,1} and not a.duplicated(['direction','rank']).any()
        q=(a.positive>=4)&(a.positive_held>=4)&(a.out>3.)&(a.validation>3.)&(a.relative>.4)&(a.support>.4)
        assert all(q==a.coherent)
        if i<0:
            y=a[(a.direction==1)&(a['rank']==0)].iloc[0]
            # Recompute three positions without downloading the full cutout.
            t=y[['t0','tm','t1']].to_numpy(float)
            truth=unit(geocentric('Sedna',t)-trajectory('Sedna')(t))
            obs=vec(y[['ra0','ram','ra1']].to_numpy(float),y[['dec0','decm','dec1']].to_numpy(float))
            gaps=AS*norm(truth-obs)
            print('Sedna RMS all bins in pixels',y.offset,'three sky gaps in arcsec',gaps.round(2))
            assert np.max(gaps)<8. and y.coherent
        for sign,h in a.groupby('direction'):
            raw=b[b.sign==sign]
            rows.append(dict(field=i,sign=sign,count=len(h),train=h.discovery_frames.iat[0],tests=h.held_frames.iat[0],
                templates=h.templates.iat[0],evaluated=h.trials.iat[0],before=raw.validation.max(),best=h.validation.max(),
                passed=h.coherent.sum()))
        f=p/f'{i}-contrast.csv'
        if f.exists():
            check=pd.read_csv(f)
            assert set(zip(check.direction,check['rank']))==set(zip(a.direction[q],a['rank'][q]))
            print(i,'local filter',check.groupby('direction').positive.agg(['size','min','max']).to_dict())
        f=p/f'{i}-simulated.csv.gz'
        if f.exists():
            y=pd.read_csv(f)
            assert set(y.sha)=={z.sha} and all(y.selected==(y.nearest<1))
            assert not any(y.passed&~y.selected)
            sims.append(y)
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    if sims:
        y=pd.concat(sims)
        print(y.groupby('flux').agg(n=('field','size'),selected=('selected','sum'),passed=('passed','sum')))
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze([int(x) for x in sys.argv[2:]])
    verify()
