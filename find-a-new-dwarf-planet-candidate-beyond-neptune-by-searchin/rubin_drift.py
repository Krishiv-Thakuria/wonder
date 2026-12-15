"""Check old sightings against other exposures, including conflicts with fast movers."""
from rubin_quartet import *
from rubin_opjoin import solve,to_obs
from sky import basis
from scipy.spatial import cKDTree

def neighborhood(d,raw):
    ids=d.utc.values.astype(int)
    points=vec(d.ra,d.dec)
    v=vec(raw.ra,raw.dec)
    keep=np.zeros(len(raw),bool)
    for day in np.unique(ids):
        idx=np.flatnonzero(raw.utc.values.astype(int)==day)
        near=cKDTree(points[ids==day]).query(v[idx])[0]*AS
        keep[idx[near<35]]=True
    return raw.iloc[np.flatnonzero(keep)].copy()

def centered(d,y):
    b=vec(d.ra,d.dec)
    v=vec(y.ra,y.dec)
    xy=AS*(v-b)@basis(b)[:2].T
    return y.assign(x=xy[:,0],y=xy[:,1],distance=norm(xy),hours=(y.utc-d.utc)*24)

def assess(t):
    a=t.assign(dt=t.utc-t.utc.mean())
    u=unit(vec(a.ra,a.dec).mean(axis=0))
    proj=AS*(vec(a.ra,a.dec)-u)@basis(u)[:2].T
    A=np.column_stack([np.ones(len(t)),a.dt.values*24])
    b=np.linalg.lstsq(A,proj,rcond=None)[0]
    rms=np.sqrt(np.mean(norm(A@b-proj)**2))
    return norm(b[1]),rms,np.ptp(a.dt)*24,norm(b[1])*np.ptp(a.dt)*24

def same_night(d,raw):
    for i,r in d.drop_duplicates('oid').iterrows():
        q=raw[abs(raw.utc-r.utc)<.30]
        y=centered(r,q)
        y=y[(y.distance<abs(y.hours)*85+.55)&(y.distance<29)&(abs(y.V-r.V)<1.35)].sort_values('utc')
        print(i,r.oid,'near',len(y),flush=True)
        if len(y)>1:print(y[['oid','hours','x','y','V','reliability','ssobjectid']].round(4).head(22).to_string(index=False))
        if len(y)>1:print('rate rms span displacement',np.round(assess(y),4),flush=True)

def check(p,d,raw):
    m=dataset()
    print('first night',assess(m.iloc[:-1]))
    for j,r in p.iterrows():
        ids=[int(x) for x in r.src.split()]
        z=pd.concat([d.iloc[ids],m],ignore_index=True).sort_values('utc')
        g=solve(to_obs(z),r[cols].to_numpy(float),r.epoch)
        q=raw[~raw.measurement_id.isin(z.measurement_id)]
        un,inv=np.unique(q.utc,return_inverse=True)
        yp,c,_=g.predict(un,'X05')
        gap=AS*norm(vec(q.ra,q.dec)-vec(*yp.T)[inv])
        keep=gap<1.2
        x=q[keep].assign(miss=gap[keep])
        new=x[~x.utc.astype(int).isin(z.utc.astype(int))]
        print('case',j,'orbit',round(r.r,2),'sources',r.src,'rms',round(g.rms,4),'additional',len(x),'independent',len(new))
        if len(new):print(new[['oid','utc','ra','dec','V','miss','templateflux']].round(5).head(12).to_string(index=False))
        if len(x):x.to_csv(area/f'case-{j}-more.csv',index=False)

def sample():
    frames=[initial(True),get_full(5)]
    for f in sorted(area.glob('patch-*.csv.gz')):frames.append(pd.read_csv(f))
    return pd.concat(frames,ignore_index=True).drop_duplicates('measurement_id').sort_values('utc').reset_index(drop=True)

if __name__=='__main__':
    p=pd.read_csv(area/'passing.csv')
    h,d=load(False,True)
    s=sorted(set(map(int,' '.join(p.src).split())))
    raw=sample()
    print('raw',len(raw),'visits',raw.visit.nunique(),flush=True)
    q=neighborhood(d.iloc[s],raw)
    q.to_csv(area/'adjacent.csv',index=False)
    same_night(d.iloc[s],q)
    check(p,d,raw)
