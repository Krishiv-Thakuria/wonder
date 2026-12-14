"""Predict which catalogued outer objects cross the DECam footprint.

Approximate orbital positions are used only to choose positive controls.
Candidate generation never sees this file. Re-integrate for precise matches.
"""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from known import Catalog
from survey_api import ROOT
from survey_fields import exposures
from sky import DATA,AS,observer,tdb,unit,vec,norm,lonlat,earth,EQ2ECL
from proximity import state
from orbit import Fit


def readh():
    lines=[s for s in (DATA/'Distant.txt').read_text().splitlines() if len(s)>=103]
    return np.array([float(s[8:13].strip() or 99.) for s in lines])


def screen():
    cat=Catalog()
    h=readh()
    assert len(h)==len(cat.name)
    e=exposures().sort_values('mjd').reset_index(drop=True)
    e['mid']=e.mjd+e.exptime/172800.
    v=vec(e.ra,e.dec)
    t=e.mid.values
    out=[]
    # Predicted geocentric coordinates at one-day cadence.
    for day, g in e.groupby(t.astype(int)):
        j=g.index.to_numpy()
        when=float(tdb(np.median(g.mid)))
        o=earth(np.array([when]))[0]
        u=cat.approx(when,o)
        # Magnitudes represent a nominal phase-free visual estimate.
        # Recompute distance at the same epoch for ranking.
        m=cat.M+(when-cat.t)*cat.n
        E=m+.85*cat.e*np.sign(np.sin(m))
        for _ in range(12):E-=(E-cat.e*np.sin(E)-m)/(1-cat.e*np.cos(E))
        r=cat.a*(1-cat.e*np.cos(E))
        keep=np.flatnonzero((r>27)&(h+10*np.log10(r)<25.2))
        tree=cKDTree(u[keep])
        hits=tree.query_ball_point(v[j],1.11*3600/AS)
        a=np.repeat(j,list(map(len,hits)))
        if not len(a):continue
        b=keep[np.concatenate(hits).astype(int)]
        x,y=lonlat(u[b])
        out.append(np.column_stack([a,b,x,y,r[b],h[b],norm(v[a]-u[b])*AS/3600]))
    d=pd.DataFrame(np.vstack(out),columns=['row','index','ra','dec','dist','H','sep'])
    sel=e.iloc[d.row.astype(int)].reset_index(drop=True)
    d['name']=cat.name[d['index'].astype(int)]
    d['day']=sel.mid.astype(int)
    d['mid']=sel.mid
    d['expnum']=sel.expnum
    d['filter']=sel['filter']
    d['depth']=sel.depth95
    d['margin']=d.depth-(d.H+10*np.log10(d.dist)-d['filter'].map(
        {'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.1}))
    d.to_csv(ROOT/'expected.csv.gz',index=False)
    return d


def exact(cat,j,t):
    a=Fit(t,'W84',np.zeros(len(t)),np.zeros(len(t)),.2,epoch=cat.t[j])
    s=state(cat,j)
    u,_,dist=a.evaluate(s,a.t,a.obs)
    return np.column_stack(lonlat(u)),dist


def rank(d):
    g=d[(d.sep<.90)&(d.margin>-.30)].drop_duplicates(['name','day'])
    r=[]
    for name,q in g.groupby('name'):
        t=q.day.values
        if len(q)<4:continue
        c=np.searchsorted(t,t+121)-np.arange(len(t))
        j=c.argmax()
        if c[j]<4:continue
        s=q.iloc[j:j+c[j]]
        if np.ptp(s.day)<4:continue
        ra,dec=lonlat(unit(vec(s.ra,s.dec).mean(axis=0)))
        r.append(dict(name=name,ra=ra,dec=dec,margin=np.median(s.margin),H=s.H.iloc[0],
            dist=s.dist.iloc[0],n=len(s),span=np.ptp(s.day),start=t[j],all=len(q)))
    res=pd.DataFrame(r).sort_values(['n','margin'],ascending=False)
    res.to_csv(ROOT/'calibrators.csv',index=False)
    return res


if __name__=='__main__':
    path=ROOT/'expected.csv.gz'
    d=pd.read_csv(path) if path.exists() else screen()
    print('coarse',len(d),d.name.nunique(),flush=True)
    x=rank(d)
    print('possible four-night calibrators',len(x))
    print(x.round(3).head(20).to_string(index=False))
