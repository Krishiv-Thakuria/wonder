"""Fit along-scan rates from the individual CCD positions, plus independent bundle motion."""
from gaia_screen import *
from ztf_extra import cols


def drift(d,raw):
    # Use one fixed tangent direction for the small span of each transit.
    m=raw[raw.transit_id.isin(d.transit_id)].copy()
    grp=m.groupby('transit_id',sort=False)
    out=[]
    for r in d.itertuples():
        x=grp.get_group(r.transit_id).sort_values('epoch_utc')
        if len(x)<3:continue
        theta=np.deg2rad(np.median(x.position_angle_scan))
        u=np.array([np.sin(theta),np.cos(theta)])
        c=vec(r.ra,r.dec)
        t=(x.epoch_utc.to_numpy()-x.epoch_utc.mean())*24
        z=AS*(vec(x.ra,x.dec)-c)@basis(c)[:2].T@u
        dr,dd=x.ra_error_random.to_numpy()/1000,x.dec_error_random.to_numpy()/1000
        var=(dr*u[0])**2+(dd*u[1])**2+2*dr*dd*x.ra_dec_correlation_random.to_numpy()*u.prod()
        wt=1/np.maximum(var,.0015**2)
        A=np.column_stack([np.ones(len(t)),t])
        if np.ptp(t)<.0001:continue
        cov=np.linalg.inv(A.T@(wt[:,None]*A))
        b=cov@(A.T@(wt*z))
        chi=np.dot(wt,(A@b-z)**2)/(len(x)-2)
        sigma=np.sqrt(cov[1,1]*max(1.,chi))
        v=x[['x_gaia','y_gaia','z_gaia']].to_numpy()
        vel=(t@v)/(t@t)*24
        # Conservative absolute bound at 28 au with the local spacecraft velocity.
        lim=AS/24*(abs(vel@basis(c)[:2].T@u)+np.sqrt(2*SYSTEM/27.))/26.6
        out.append(dict(row=r.Index,transit_id=r.transit_id,n=len(x),dt=np.ptp(t)*3600,al=b[1],unc=sigma,
            angle=np.rad2deg(theta),limit=lim,chi=chi,z=(abs(b[1])-lim)/sigma))
    return pd.DataFrame(out)

def motion(r,x):
    y=x[x.source_id==r.source_id]
    t=y.mjd.to_numpy()
    if len(y)<2 or np.ptp(t)>3:return np.nan,np.nan
    t=(t-t.mean())*24
    xy=AS*(vec(y.ra,y.dec)-vec(r.ra,r.dec))@basis(vec(r.ra,r.dec))[:2].T
    a=np.column_stack([np.ones(len(y)),t])
    v=np.linalg.lstsq(a,xy,rcond=None)[0]
    return norm(v[1]),norm(a@v-xy).max()

def table(d,a):
    g=d.copy()
    full=read(False)
    g[['rate','scatter']]=[motion(r,full) for r in d.itertuples()]
    g=g.join(a.set_index('row')[['al','unc','z','limit']])
    # A bundle with two transits cannot itself test constant-velocity consistency.
    g['members']=g.source_id.map(full.groupby('source_id').size())
    return g

def run(freeze):
    a,b,d=load()
    for test,tag in [(True,'known'),(False,'links')]:
        p=saved/f'gaia4-{tag}-rates.csv'
        q=read(True) if test else d
        if freeze:drift(q,data(test)).to_csv(p,index=False)
        y=pd.read_csv(p)
        print(tag,len(y),'3 sigma outside',sum(y.z>3),'median sigma',round(y.unc.median(),3),flush=True)
    z=pd.read_csv(saved/'gaia4-stars.csv')
    g=table(d,y)
    g['star']=g.index.isin(z[(z['shift']==0)&(z.sep<.6)].row)
    g['fast']=(g.rate>8.)&(g.members>=3)&(g.scatter<2.)
    g['nfit']=a.gaia.value_counts()
    print(g[~g.star][['members','rate','scatter','al','limit','unc','z','nfit']].round(2).to_string())
    print('star',g[g.star].nfit.sum(),'additional fast',g[(~g.star)&g.fast].nfit.sum())
    return g

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    run(p.parse_args().freeze)
