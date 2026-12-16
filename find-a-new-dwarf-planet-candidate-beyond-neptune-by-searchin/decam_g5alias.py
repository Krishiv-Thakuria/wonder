"""Audit the two observing seasons filed by the MPC under 2015 KO162 separately."""
from decam_g5six import *
from decam_g5jpl import position,compare,fields
from orbit import Fit
from sky import DATA
import json

def freeze():
    from duplicate import archive
    raw=archive('2015 KO162')
    text=(DATA/'2015_KO162.obs80').read_text().splitlines()
    assert len(raw)==len(text)==29
    z=pd.DataFrame({k:raw[k] for k in ['mjd','ra','dec','mag']})
    z['site']=np.char.decode(raw['code'])
    z['packed']=[l[:12].strip() for l in text]
    z['band']=np.char.decode(raw['band'])
    z.to_csv(root/'published.csv',index=False)
    h=pd.read_csv(home/'jpl-six.csv',dtype={'pdes':str})
    h.to_csv(root/'jpl-check.csv',index=False)
    j=json.loads((home/'sbdb-2025MF352.json').read_bytes())
    assert j['object']['des']=='2015 KO162'
    keys=['des','des_alt','orbit_id','spkid','fullname']
    (root/'alias.json').write_text(json.dumps({k:j['object'][k] for k in keys},indent=2)+'\n')

def separations(f,z):
    u,cv,_=f.predict(z.mjd.to_numpy(),z.site.to_numpy())
    return AS*norm(vec(*u.T)-vec(z.ra,z.dec)),np.sqrt(np.linalg.eigvalsh(cv)[:,1])

def rms(v):return np.sqrt(np.mean(v*v))

def audit(save=False):
    raw=pd.read_csv(root/'published.csv')
    alias=json.loads((root/'alias.json').read_text())
    assert alias['des']=='2015 KO162' and {'des':'2025 MF352'} in alias['des_alt']
    b=raw.site=='X05'
    assert b.sum()==21 and set(raw.loc[~b,'site'])=={'W84'}
    raw['sig']=np.where(b,.12,.28)
    x,r=data()
    y=pd.read_csv(root/'conditional.csv')
    obs=raw.copy()
    for tag,z in [('four',x),('five',y[y.mjd<59418]),('six',y)]:
        f=solve(z,r)
        gap,sigma=separations(f,raw)
        obs[tag]=gap;obs[tag+'_major']=sigma
        print(tag,len(z),'2015 range',gap[~b].min().round(3),gap[~b].max().round(3),
              '2025 RMS, maximum, formal major',np.round([rms(gap[b]),max(gap[b]),np.median(sigma[b])],4))
        assert max(gap[b])<.6 and min(gap[~b])>2200.
    # Check that the published solution really is competitive on its own data.
    # The public orbit uses its own weights and observation selection.
    cat=pd.read_csv(root/'jpl-check.csv',dtype={'pdes':str})
    state,epoch=position(cat[cat.pdes=='2015 KO162'])
    h=Fit(raw.mjd,raw.site,raw.ra,raw.dec,raw.sig,epoch=epoch[0],limits=(49000.,63000.))
    obs['jpl']=AS*norm(h.evaluate(state[0],h.t,h.obs)[0]-h.v)
    h.solve(state[0])
    obs['refit']=norm(h.res)
    print('catalog directions RMS',round(rms(obs.jpl),4),'independent refit of 29',round(h.rms,4))
    assert h.rms<.36
    # Join only X05 records to the DECam fit. All eight older KO162 points
    # remain outside this proposed association.
    z=pd.concat([y.assign(site='W84'),raw[b].assign(objectid='X05-2025')],ignore_index=True)
    g=Fit(z.mjd,z.site,z.ra,z.dec,z.sig,epoch=f.epoch,limits=(49000.,63000.)).solve(f.state)
    obs['proposed']=separations(g,raw)[0]
    z['east'],z['north']=g.res.T
    print('conditional orbit',len(z),round(g.rms,5),round(g.chi2,3),{k:round(float(v),6) for k,v in elements(g.state).items()})
    assert len(z)==47 and g.rms<.19 and obs.proposed[~b].min()>2200.
    if save:
        obs.to_csv(root/'predictions.csv',index=False)
        z.to_csv(root/'combined.csv',index=False)
        pd.DataFrame([[g.epoch,*g.state]],columns=['epoch']+statecols).to_csv(root/'proposed.csv',index=False)
    if '--catalog' in sys.argv:
        t=compare(cat[fields.split(',')],y,f)
        m=cat.merge(t,on='pdes',suffixes=('_saved','_new'))
        assert len(m)==len(cat) and np.max(abs(m.min_full_saved-m.min_full_new))<.01
    return g

if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    audit('--freeze' in sys.argv)
