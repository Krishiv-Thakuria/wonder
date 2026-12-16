"""Check the remaining adjacent-night leaders including the additional fields."""
from decam_colorprior import *
def examine(d,m):
    folder=work/'prior'
    folder.mkdir(exist_ok=True)
    for key in d.id:
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        z=m[m.objectid==key].sort_values('mjd')
        if not len(z):continue
        t=z.iloc[0]
        target=folder/(key+'.csv')
        if target.exists():continue
        live=not (folder/(key+'.txt')).exists()
        a=lookup(SimpleNamespace(ra=t.ra,dec=t.dec,mjd=t.mjd,id=key),folder,'W84')
        name=identification(a)
        print('check',key,name,flush=True)
        if live:time.sleep(67)
        if not name:continue
        y=ephemeris(name,z.mjd.to_numpy(),'W84',folder)
        gap=AS*norm(vec(*y.T)-vec(z.ra,z.dec))
        z.assign(body=name,jplra=y[:,0],jpldec=y[:,1],gap=gap).to_csv(target,index=False)
        print('identified',key,name,max(gap),flush=True)
        time.sleep(24)
if __name__=='__main__':
    d=pd.read_csv(work/'strong.csv').head(12)
    y=pd.concat([pd.read_csv(g) for g in work.glob('???/exact-*/measure.csv.gz')]).drop_duplicates('measid')
    examine(d,timed(y[y.objectid.isin(d.id)],all_visits()))
