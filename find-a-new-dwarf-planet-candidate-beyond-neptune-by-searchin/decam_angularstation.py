"""A main-belt asteroid masquerading as a distant object near a stationary point."""
from decam_angularsingle import *
from canfind_validate import rate
from reflex_inner import ephemeris
from season_fifth import predict
from sky import observer,tdb
import shutil
archive=Path('measurements')/'angular-station'
key='131114_2483'
def freeze():
    ex=all_visits()
    src=work/'1009'/'single'
    archive.mkdir(exist_ok=True)
    for f in ['motion.csv','direct.csv.gz','plan.csv','objects.csv.gz']:
        shutil.copyfile(src/f,archive/f)
    for f in src.glob('*.txt'):
        lines=f.read_text().splitlines()
        (archive/f.name).write_text('\n'.join(x.rstrip() for x in lines if not x.startswith('# Ticket'))+'\n')
    x=pd.read_csv(src/'motion.csv')
    ex[ex.exposure.isin(x.exposure)].to_csv(archive/'visits.csv',index=False)
def replay():
    m=pd.read_csv(archive/'motion.csv')
    ex=pd.read_csv(archive/'visits.csv')
    assert m.expnum.is_unique and m.measid.is_unique and m.objectid.unique().tolist()==[key]
    np.testing.assert_allclose(m.mjd,m.start+m.exptime/172800,rtol=0,atol=1.e-8)
    r=rate(m,ex.set_index('exposure'))
    print('rate', {k:round(float(r[k]),5) for k in ['span','vx','vy','err','rms','sig','V']})
    b=profile(m,nr=990,nv=29)
    s=b[b.delta<9]
    print('conditional on bound and distant',s[['r','H','rms','max','chi']].agg(['min','max']).round(5))
    a=pd.read_csv(archive/'direct.csv.gz')
    d=pd.read_csv(archive/'plan.csv')
    v=predict(s[statecols].to_numpy(),tdb(d.mid.to_numpy())-s.epoch.iloc[0],observer(d.mid.to_numpy(),'W84'))[0]
    for j,h in enumerate(d.itertuples()):
        x=a[a.exposure==h.exposure]
        tree=cKDTree(vec(x.ra,x.dec))
        print(h.expnum,'count',len(x),'center',AS*tree.query(vec(h.pra,h.pdec))[0],
              'grid',AS*min(tree.query(v[:,j])[0]))
    text=(archive/(key+'.txt')).read_text()
    line=next(z for z in text.splitlines() if z.count('|')>=8 and not z.startswith('#'))
    parts=[z.strip() for z in line.split('|')]
    print('SkyBoT',parts[0],parts[1],parts[4],parts[7:10])
    assert parts[1]=='2005 TD83'
    # Read the Horizons positions for the actual exposure midpoints from the archive.
    pos=ephemeris(parts[1],m.mjd.to_numpy(),'W84',archive)
    err=AS*norm(vec(*pos.T)-vec(m.ra,m.dec))
    print('Horizons',len(err),'min median max',np.quantile(err,[0,.5,1.]))
    assert len(err)==22 and max(err)<.10
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze()
    replay()
