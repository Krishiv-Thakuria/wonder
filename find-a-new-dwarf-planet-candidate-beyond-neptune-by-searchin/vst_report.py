"""Replay the VST quartet and compare it with independent orbit predictions."""
from vst_blind import *
import shutil

def freeze():
    for src in ['done.json','hashes.csv','fits.csv','measured.csv']:
        shutil.copyfile(base/'field0'/src,saved/('vst-0-'+src))

def report():
    h=pd.read_csv(saved/'vst-0-hashes.csv')
    m=pd.read_csv(saved/'vst-0-measured.csv')
    z=pd.read_csv(saved/'vst-0-fits.csv')
    a=pd.read_csv(saved/'vst-controls.csv')
    u=a.sort_values('sep').drop_duplicates('tile')
    assert len(u)==5 and u.sep.max()<.25
    assert len(z)==1 and set(m.id)==set(u[u.name=='Gonggong'].id)
    assert all(h.sha==h.tile.map(u.set_index('tile').sha))
    print(json.loads((saved/'vst-0-done.json').read_text()))
    f=solve_four(m,{(0,1,2,3)})
    assert len(f)==1 and abs(f.rms.iloc[0]-z.rms.iloc[0])<.0001
    b=f.iloc[0]
    initial=b[cols].values.astype(float)
    print('new fit',b.near,'r',b.r,'rms',b.rms,'span',b.span)
    for name,d in u.groupby('name'):
        v=direction(name,d.mjd.to_numpy())
        miss=AS*norm(v-vec(d.ra,d.dec))
        print('independent',name,'arcsec',miss.round(4))
    for i,s in m.iterrows():
        w=m.drop(index=i)
        y=Fit(w.mjd,site,w.ra,w.dec,.22,epoch=b.epoch,limits=(m.mjd.min(),m.mjd.max())).solve(initial)
        p,c,r=y.predict(np.array([s.mjd]),site)
        miss=AS*norm(vec(*p[0])-vec(s.ra,s.dec))
        print('omitted',s.id,'miss',round(miss,4),'major axis',round(np.linalg.eigvalsh(c[0])[-1]**.5,4))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    report()
