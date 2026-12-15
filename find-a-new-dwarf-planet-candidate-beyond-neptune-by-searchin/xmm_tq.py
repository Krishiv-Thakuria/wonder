"""Does the nearest known body explain the measured position and angular velocity?"""
from xmm_twenty import *
from duplicate import archive
def past():
    a=archive('2015 TQ454')
    b=pd.DataFrame({k:a[k] for k in ('mjd','ra','dec','mag')})
    b['code']=np.char.strip(np.char.decode(a['code']))
    b['filter']=np.char.strip(np.char.decode(a['band']))
    return b
def known_test(b,d,s):
    n=s[s.name=='2015 TQ454'].iloc[0]
    u=n[cols].to_numpy(float)
    def joint(extra,start):
        a=pd.concat([b,extra.assign(code='X05',mjd=extra.utc)],ignore_index=True)
        return Fit(a.mjd,a.code,a.ra,a.dec,.15,epoch=n.epoch).solve(start)
    g=joint(d[:0],u)
    for k in (0,1,len(d)):
        f=joint(d.iloc[:k],g.state)
        y=at(f,d)
        print('TQ454',k,'span',np.ptp(np.r_[b.mjd,d.utc.iloc[:k]]),'rms',f.rms,
            'max',norm(f.res).max(),'dist',y.dist.round(3).tolist(),'formal',y.sigma.round(3).tolist(),flush=True)
    return f
if __name__=='__main__':
    d,r=next((d,r) for lab,r,d in unpack(final=1) if tag(lab,r)=='000-0-1')
    known_test(past(),d,near(update(),d))

def test_later(b,d,s,earlier):
    n=s[s.name=='2015 TQ454'].iloc[0]
    old=d[d.measurement_id.isin(earlier.diaSourceId)]
    held=d[~d.measurement_id.isin(earlier.diaSourceId)]
    a=pd.concat([b,old.assign(code='X05',mjd=old.utc)],ignore_index=True)
    g=Fit(a.mjd,a.code,a.ra,a.dec,.15,epoch=n.epoch).solve(n[cols].to_numpy(float))
    z=at(g,held)
    print('earlier Rubin',len(old),'span',np.ptp(a.mjd),'held',len(held),'error',z.dist.tolist(),'formal',z.sigma.tolist(),flush=True)
    return g
