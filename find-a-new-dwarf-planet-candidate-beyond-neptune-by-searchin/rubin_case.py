"""Check a candidate from a selected cross-survey batch."""
import rubin_80 as inspect
from rubin_80 import base,saved,model,pd,np,AS,norm,vec,argparse


def read(name,k,live):
    w=base/name
    key=f'{name}-{k}'
    inspect.w=w
    inspect.folder=w/f'test-{k}'
    inspect.folder.mkdir(exist_ok=True,parents=True)
    if live:
        v=pd.read_csv(w/'verified.csv',dtype={'name':str})
        d=pd.read_csv(w/'support.csv',dtype={'name':str,'code':str})
        b=v.iloc[k]
        ids=(b.ids+' '+b.extra).split()
        m=d[d.id.isin(ids)]
        assert len(m)==b.n
    else:
        b=pd.read_csv(saved/(key+'-model.csv'),dtype={'name':str}).iloc[0]
        m=pd.read_csv(saved/(key+'-obs.csv'),dtype={'name':str,'code':str})
    return key,b,m.sort_values('mjd').reset_index(drop=True)


def run(a):
    key,b,m=read(a.batch,a.case,a.live or a.rubin or a.freeze)
    g=model(b,m)
    if a.rubin:inspect.rubin(g,m)
    if a.live:inspect.live(m)
    if a.freeze:
        b.to_frame().T.to_csv(saved/(key+'-model.csv'),index=False)
        m.to_csv(saved/(key+'-obs.csv'),index=False)
        f=inspect.folder
        if (f/'stack.csv').exists():(saved/(key+'-stack.csv')).write_bytes((f/'stack.csv').read_bytes())
        if (f/'other.csv').exists():
            t=pd.read_csv(f/'other.csv').sort_values('sep').drop_duplicates('visit')
            t.to_csv(saved/(key+'-other.csv'),index=False)
    if not (a.live or a.rubin):
        if (saved/(key+'-stack.csv')).exists():
            z=pd.read_csv(saved/(key+'-stack.csv'))
            print('central stack scores',z.pivot(index='id',columns='band',values='sn').round(2))
        if (saved/(key+'-other.csv')).exists():
            z=pd.read_csv(saved/(key+'-other.csv'))
            y=g.predict(z.utc.values,'X05')[0]
            d=AS*norm(vec(z.ra,z.dec)-vec(*y.T))
            np.testing.assert_allclose(d,z.sep,atol=.003,rtol=.0001)
            print('independent visits',z[abs(z.utc-m.mjd.max())>.5][['utc','sep','sigma']].round(2).head(10))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('batch')
    p.add_argument('case',type=int,default=0,nargs='?')
    for opt in ['live','rubin','freeze']:p.add_argument('--'+opt,action='store_true')
    run(p.parse_args())
