"""Check additional nights predicted by the 2014 arc plus one 2017 source."""
from canfind_link import *
def matches(w=base):
    d=prepare(w)
    x=pd.read_csv(w/'motion.csv')
    f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=tdb(x.mjd.to_numpy()).mean()).solve(pd.read_csv(w/'family.csv').iloc[0][statecols].to_numpy(float))
    t=pd.read_csv(w/'links.csv').set_index('id')
    a=t.loc['105975_17711']
    g=Fit(d.mid,'W84',d.ra,d.dec,.2,epoch=f.epoch)
    vel=a[statecols].to_numpy(float)
    v=g.evaluate(vel,g.t,g.obs)[0]
    y=d.assign(sep=AS*norm(v-g.v))
    return y[y.sep<1.5].copy()
def get():
    p=base/'second'
    p.mkdir(exist_ok=True)
    a=matches()
    print(a[['id','mid','sep','ndet','V']].round(4).to_string(index=False),flush=True)
    a.to_csv(p/'hits.csv',index=False)
    return measure(a,p)
if __name__=='__main__':get()
