"""Check the 31.9 day track and its alternative extensions across three seasons."""
from canfind_repeats import *
from pathlib import Path
import tempfile,shutil
archive=Path('measurements')/'canfind-99232'
def freeze():
    w=folder/'window-99232'
    archive.mkdir(exist_ok=True)
    names=['motion.csv','family.csv','links.csv','visits.csv']
    names.extend(f.name for f in w.glob('other-*.csv.gz'))
    used=set()
    for label in ['repeats','repeats2']:
        names.extend(str(f.relative_to(w)) for f in (w/label).rglob('*.csv*'))
    for name in names:
        (archive/name).parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(w/name,archive/name)
        if name.endswith('measure.csv.gz') or name=='motion.csv':used.update(pd.read_csv(w/name).exposure)
    ex=all_visits()
    y=pd.read_csv(w/'motion.csv')
    ids=np.zeros(len(ex),dtype=bool)
    for l in [links,extra]:
        for a,h in l:
            p=w/('repeats' if l==links else 'repeats2')
            x=pd.read_csv(p/'measure.csv.gz')
            v=pd.concat([y,x[x.objectid.isin([a,h])]])
            ids|=AS*norm(vec(ex.ra,ex.dec)-vec(v.ra.mean(),v.dec.mean()))<14.*3600
    ex[ids|ex.exposure.isin(used)].to_csv(archive/'camera.csv.gz',index=False)
def replay(full=False):
    w=archive
    ex=pd.read_csv(w/'camera.csv.gz')
    x=pd.read_csv(w/'motion.csv')
    s=profile(x)
    s=s[s.delta<9]
    print('2013',len(x),len(s),s.iloc[0][['r','rho','rms','H']].to_dict())
    np.testing.assert_allclose(s[statecols],pd.read_csv(w/'family.csv')[statecols],atol=1.e-8)
    with tempfile.TemporaryDirectory() as t:
        u=Path(t)
        for f in w.glob('*.csv*'):
            if f.name=='camera.csv.gz' or (full and f.name=='links.csv'):continue
            shutil.copyfile(f,u/f.name)
        link(u)
        for label in ['repeats','repeats2']:
            shutil.copytree(w/label,u/label)
            more=label=='repeats2'
            check(u,ex,True,more)
            p=u/label
            for a,h in (extra if more else links):
                x=pd.read_csv(p/f'plan-{a}.csv')
                y=pd.read_csv(w/label/f'plan-{a}.csv')
                assert list(x.expnum)==list(y.expnum)
                np.testing.assert_allclose(x[['pra','pdec']],y[['pra','pdec']],rtol=0,atol=1.e-6)
            additional(p,False,more)
        streaks(u/'repeats2',ex)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--full',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    replay(a.full)
