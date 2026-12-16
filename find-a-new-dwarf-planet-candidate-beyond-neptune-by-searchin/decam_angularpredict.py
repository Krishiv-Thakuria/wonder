"""Look up positions independent of each proposed set of three measured rates."""
from decam_angularcheck import *
from decam_colorblind import retrieve,neighbors,forecast
def targets(w,ex):
    dest=w/'predictions'
    dest.mkdir(exist_ok=True)
    b=pd.read_csv(w/'orbits.csv')
    q=b[(b.e<1)&(b.q>15)&(b.H<5.8)&(b.p>.01)].sort_values(['dV','p'],ascending=[True,False]).reset_index(drop=True)
    q.to_csv(dest/'four.csv',index=False)
    m=pd.read_csv(w/'measure.csv.gz')
    m=m[m.objectid.isin(' '.join(q.ids).split())]
    m.to_csv(dest/'measure.csv.gz',index=False)
    print('orbits',len(q),'positions',len(m),flush=True)
    return dest,q
def run(w,ex):
    dest,q=targets(w,ex)
    for j,r in q.iterrows():
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        f=dest/f'objects-{r.trial}.csv.gz'
        if f.exists():continue
        y=forecast(dest,j,ex).drop_duplicates('night').head(21)
        if not len(y):continue
        y.to_csv(dest/f'plan-{r.trial}.csv',index=False)
        d=y.assign(ra=y.pra,dec=y.pdec)
        z=retrieve(d,f,.0041)
        print('trial',r.trial,'dates',len(y),'entries',len(z),flush=True)
        check(y,z)
        time.sleep(76)
def check(y,z):
    ii,jj=np.nonzero(abs(z.mjd.to_numpy()[:,None]-y.mjd.to_numpy())<.04)
    a=z.iloc[ii].copy()
    a['sep']=AS*norm(vec(a.ra,a.dec)-vec(y.pra,y.pdec)[jj])
    a['sig']=y.sig.to_numpy()[jj]
    a['expnum']=y.expnum.to_numpy()[jj]
    a=a[a.sep<14.7]
    if len(a):print(a.nsmallest(4,'sep')[['id','mjd','ndet','expnum','sep','sig']].round(3).to_string(index=False),flush=True)
    return a
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',type=int)
    ex=all_visits()
    for i in p.parse_args().fields:run(work/f'{i:04d}',ex)

def audit(w,tag="predictions"):
    p=w/tag
    m=pd.read_csv(p/'measure.csv.gz')
    d=pd.read_csv(p/'four.csv').set_index('trial')
    rows=[]
    dropped=0
    for f in sorted(p.glob('objects-*.csv.gz')):
        k=int(f.name.split('-')[1].split('.')[0])
        ids=d.loc[k].ids.split()
        y=pd.read_csv(p/f'plan-{k}.csv')
        z=pd.read_csv(f)
        # Reject nights already in the orbit, including across UTC midnight.
        night=(m.loc[m.objectid.isin(ids),'mjd']-.6).astype(int)
        b=y[~(y.mid-.6).astype(int).isin(night)].copy()
        b=b.drop_duplicates(subset=['expnum'])
        dropped+=len(y)-len(b)
        z=z[(~z.id.isin(ids))&(z.deltamjd<.39)]
        ii,jj=np.nonzero(abs(z.mjd.to_numpy()[:,None]-b.mjd.to_numpy())<.00006+z.deltamjd.to_numpy()[:,None]*.74)
        a=z.iloc[ii].copy()
        a['sep']=AS*norm(vec(a.ra,a.dec)-vec(b.pra,b.pdec)[jj])
        a['sig']=b.sig.to_numpy()[jj]
        a['expnum']=b.expnum.to_numpy()[jj]
        a['ratio']=a.sep/np.hypot(a.sig,.26)
        a=a[a.sep<14.65]
        rows.append(dict(trial=k,n=len(b),nights=(b.mid-.6).astype(int).nunique(),objects=len(a),closest=a.sep.min(),best=a.ratio.min()))
        if len(a) and a.ratio.min()<5:print(k,a.nsmallest(3,'ratio')[['id','ndet','expnum','sep','sig','ratio']].round(3).to_string(index=False))
    t=pd.DataFrame(rows)
    if len(t):print(w.name,len(t),'tests',t.n.sum(),'trial nights',t.nights.sum(),'removed',dropped,'nearest',t.closest.min(),'best ratio',t.best.min())
    return t
