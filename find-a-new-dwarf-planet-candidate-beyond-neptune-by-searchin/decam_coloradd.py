"""Check exposure times for nearby NSC sources on other nights of the motion-selected fits."""
from decam_colorblind import *
def possible(p,t):
    a=pd.read_csv(p/f'deep-{t}.csv.gz')
    d=pd.read_csv(p/f'plan-{t}.csv')
    i,j=np.nonzero(abs(a.mjd.to_numpy()[:,None]-d.mjd.to_numpy())<.055)
    q=a.iloc[i].copy()
    q['sep']=AS*norm(vec(q.ra,q.dec)-vec(d.pra,d.pdec)[j])
    return q[q.sep<10.].sort_values('sep').drop_duplicates('id')
def more(p,t,y,ex):
    r=pd.read_csv(p/'four.csv').set_index('trial').loc[t]
    m=timed(pd.read_csv(p/'measure.csv.gz'),ex)
    x=m[m.objectid.isin(r.ids.split())]
    f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=r.epoch,limits=(55300.,59200.)).solve(r[cols].to_numpy(float))
    u=timed(y,ex)
    rd,c,_=f.predict(u.mjd.to_numpy(),'W84')
    u['off']=AS*norm(vec(*rd.T)-vec(u.ra,u.dec))
    u['major']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    u['dev']=u.off/np.hypot(u.major,u.sig)
    print('test',t,u[['objectid','expnum','mjd','V','off','major','sig','dev']].round(4).to_string(index=False))
    return u
def check(p,ex,live=False):
    r=pd.read_csv(p/'four.csv')
    for t in r.trial:
        a=possible(p,t)
        print('trial',t,'sources within 10 arcsec',len(a),flush=True)
        if not len(a):continue
        u=p/f'add-{t}'
        if live:
            u.mkdir(exist_ok=True)
            raw=measure(a,u)
        else:raw=pd.read_csv(u/'measure.csv.gz')
        more(p,t,raw,ex)
if __name__=='__main__':
    ex=all_visits()
    for key in ['union-4','union-0-1']:check(work/key/'follow',ex,True)
