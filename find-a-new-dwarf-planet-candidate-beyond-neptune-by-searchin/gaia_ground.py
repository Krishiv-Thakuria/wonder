"""Check all ITF visit centroids on the Gaia orbits against repeated NSC sources."""
from gaia_screen import *
from survey_api import nsc


def targets():
    a,b,d=load()
    pts=[]
    for (seed,extra),q in b[b.code!='Gaia'].groupby(['seed','extra']):
        for _,s in q.sort_values('mjd').groupby((q.sort_values('mjd').mjd.diff().fillna(0)>.51).cumsum()):
            v=vec(s.ra,s.dec)
            x=unit(v.mean(axis=0))
            ra,dec=lonlat(x)
            pts.append(dict(seed=seed,extra=extra,label=' '.join(sorted(s.id)),name=s.name.iloc[0],
                code=s.code.iloc[0],mjd=s.mjd.mean(),mag=s.mag.median(),ra=ra,dec=dec,n=len(s),span=np.ptp(s.mjd)*86400.))
    t=pd.DataFrame(pts)
    assert len(t)==len(a)*3
    return t


def gather():
    d=targets().drop_duplicates('label').sort_values('label').reset_index(drop=True)
    print(len(d),'ground visits',flush=True)
    records=[]
    for k in range(0,len(d),24):
        if (ROOT/'halt').exists() or (store/'stop').exists():return
        a=d.iloc[k:k+24]
        cones=['q3c_radial_query(ra,dec,%.9f,%.9f,0.004)'%(r.ra,r.dec) for r in a.itertuples()]
        sql='select id,ra,dec,ndet,deltamjd,gmag,rmag,imag,zmag from nsc_dr2.object where ndet>=3 and deltamjd>90 and ('+' or '.join(cones)+')'
        p=store/(hashlib.sha256(sql.encode()).hexdigest()[:16]+'.csv.gz')
        if not p.exists():
            raw=nsc(sql)
            if not raw.startswith(b'id,ra,'):raise ValueError(raw[:90])
            write(p,raw)
            time.sleep(25)
        x=pd.read_csv(p)
        print(k,'sources',len(x),flush=True)
        if not len(x):continue
        tree=cKDTree(vec(x.ra,x.dec))
        for sh in (0,-6,6,-12,12):
            dist,idx=tree.query(vec(a.ra,a.dec+sh/3600.))
            b=x.iloc[idx].copy()
            b['label']=a.label.values
            b['shift']=sh
            b['sep']=dist*AS
            records.append(b[b.sep<1.8])
        pd.concat(records,ignore_index=True).to_csv(store/'ground.csv',index=False)
    pd.concat(records,ignore_index=True).to_csv(saved/'gaia4-ground.csv',index=False)


def inspect_ground(file):
    a,b,d=load()
    visits=targets()
    stars=pd.read_csv(saved/'gaia4-stars.csv')
    ns=pd.read_csv(file)
    for rad in (.4,.6,.8,1.):
        match=ns[ns.sep<rad]
        visits['fixed']=visits.label.isin(match[match['shift']==0].label)
        q=a.merge(visits.groupby(['seed','extra']).fixed.sum().rename('ground'),on=['seed','extra'])
        q['star']=q.gaia.isin(stars[(stars['shift']==0)&(stars.sep<rad)].row)
        h=q[(q.ground==0)&(~q.star)]
        print(rad,match.groupby('shift').label.nunique().to_dict(),'fixed',q.ground.value_counts().to_dict(),'clear both',len(h))
        if rad==.6:print(h[['seed','extra','gaia','r','q','H','rms','held']].sort_values('rms').head(10).round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    if p.parse_args().live:gather()
    inspect_ground(saved/'gaia4-ground.csv')
