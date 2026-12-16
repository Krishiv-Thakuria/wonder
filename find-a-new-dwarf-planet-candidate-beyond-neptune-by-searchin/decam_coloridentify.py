"""Check the unassigned triples one visit at a time, using SkyBoT for names only."""
from decam_colorblind import *
from decam_colorprior import lookup,identification,ephemeris,SimpleNamespace
def live(fields,ex):
    w=work/('union-'+'-'.join(map(str,fields)))
    s=targets(w)
    folder=work/'prior'
    folder.mkdir(exist_ok=True)
    raw=pd.concat([pd.read_csv(g) for i in fields for g in (work/f'{i:03d}').glob('exact-*/measure.csv.gz')]).drop_duplicates('measid')
    a=timed(raw[raw.objectid.isin(' '.join(s.ids).split())],ex)
    for r in s.itertuples():
        for key in r.ids.split():
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            u=a[a.objectid==key].sort_values('mjd')
            t=u.iloc[0]
            p=folder/(key+'.csv')
            if not p.exists():
                new=not (folder/(key+'.txt')).exists()
                name=identification(lookup(SimpleNamespace(ra=t.ra,dec=t.dec,mjd=t.mjd,id=key),folder,'W84'))
                print(r.trial,key,name,flush=True)
                if new:time.sleep(47)
                if name:
                    y=ephemeris(name,u.mjd.to_numpy(),'W84',folder)
                    gap=AS*norm(vec(*y.T)-vec(u.ra,u.dec))
                    u.assign(body=name,jplra=y[:,0],jpldec=y[:,1],gap=gap).to_csv(p,index=False)
                    time.sleep(22)
            if p.exists():
                x=pd.read_csv(p)
                print(r.trial,key,x.body.iat[0],x.gap.max(),flush=True)
if __name__=='__main__':
    ex=all_visits()
    for fields in [[4],[0,1]]:live(fields,ex)
