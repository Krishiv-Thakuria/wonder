"""Establish overlap of slow NOIRLab tracks with named and anonymous MPC data."""
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from dad_tracks import sample,base
from sky import AS,tdb,observer,vec,norm,basis,rows,MU
from known import Catalog
from proximity import state
from orbit import Fit


def overlap(d):
    db=rows()
    anchors=db[(db['code']==b'W84')&(db['mjd']>=d.mjd.min()-.02)&(db['mjd']<=d.mjd.max()+.02)]
    print('anonymous W84',len(anchors),flush=True)
    direction=vec(anchors['ra'],anchors['dec'])
    tree=cKDTree(direction)
    u=vec(d.ra,d.dec)
    tests=tree.query_ball_point(u,1.5/AS)
    items=[]
    for i,a in enumerate(tests):
        if not a:continue
        q=anchors[a]
        b=abs(q['mjd']-d.mjd.iloc[i])*86400.
        delta=AS*norm(direction[a]-u[i])
        for j in np.flatnonzero(b<130):
            items.append(dict(idx=i,key=d.key.iloc[i],mjd=d.mjd.iloc[i],itf=q['name'][j].decode().strip(),
                              seconds=b[j],sep=delta[j]))
    return pd.DataFrame(items)


def catalog(u,d):
    c=Catalog()
    estimates={}
    db=[]
    for i,r in enumerate(u.itertuples()):
        k=int(r.mjd)
        if k not in estimates:
            estimates[k]=c.approx(float(tdb(k+.5)),observer(np.array([k+.5]),'W84')[0])
        ds=norm(estimates[k]-vec(r.ra,r.dec))*AS
        near=int(np.argmin(ds))
        item=dict(key=r.key,approx=c.name[near],distance=ds[near])
        jj=np.flatnonzero(ds<750)
        if len(jj):
            p=d[d.key==r.key]
            for j in jj:
                f=Fit(p.mjd.values,'W84',p.ra.values,p.dec.values,.25,epoch=c.t[j])
                pos=f.evaluate(state(c,j),f.t,f.obs)[0]
                sep=AS*norm(pos-f.v)
                if np.median(sep)<item.get('median',np.inf):
                    item.update(nearest=c.name[j],median=np.median(sep),maximum=np.max(sep),index=j)
        db.append(item)
        if (i+1)%200==0:
            print('checked',i+1,'matches',sum(x.get('median',999)<2 for x in db),flush=True)
            pd.DataFrame(db).to_csv(base/'partial.csv',index=False)
    return pd.DataFrame(db)


def run():
    d=sample()
    u=pd.read_csv(base/'tracks.csv')
    b=overlap(d)
    b.to_csv(base/'overlap.csv',index=False)
    print('matched observations',b.idx.nunique(),'groups',b.key.nunique(),'names',b.itf.nunique(),flush=True)
    print(b[['seconds','sep']].quantile([.05,.5,.95]).to_string(),flush=True)
    u['itf']=u.key.map(b.groupby('key').idx.nunique()).fillna(0).astype(int)
    u['same_name']=u.movid.isin(b.itf)
    s=u.sort_values(['itf','V','rms'])
    print(s[s.itf==0][['movid','V','ra','dec','mjd','span','rms','speed','mpcid']].head(10).round(4).to_string(index=False),flush=True)
    z=catalog(s,d)
    a=u.merge(z,on='key')
    a.to_csv(base/'screen.csv',index=False)
    print('counts',pd.crosstab(a.itf>0,a['median'].fillna(999)<2).to_string(),flush=True)
    h=a[(a.itf==0)&(a['median'].fillna(999)>5)&a.mpcid.isna()]
    print('left',len(h),'V<23',sum(h.V<23))
    print(h.nsmallest(12,'V')[['movid','V','N','ra','dec','span','rms','speed','mpcid','approx','distance','median']].round(3).to_string(index=False))


if __name__=='__main__':run()
