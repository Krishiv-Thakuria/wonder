"""Verify detector coverage, positions and shifted controls in VISTA products."""
from vista_select import *
from sky import basis
from scipy.spatial import cKDTree
def read_chip(f,k):
    c=f[k]
    h=c.header
    assert h['TUNIT59'].lower()=='radians'
    a=c.data
    b=pd.DataFrame({key:a[col].astype(float) for key,col in zip(
       ['n','x','y','flux','error','flag','class','conf','shape'],
       ['Sequence_number','X_coordinate','Y_coordinate','Aper_flux_3','Aper_flux_3_err','Error_bit_flag','Classification','Av_conf','Ellipticity'])})
    b['ra']=np.rad2deg(a['RA'].astype(float))
    b['dec']=np.rad2deg(a['DEC'].astype(float))
    b['chip']=k
    b['sn']=b.flux/b.error
    b['instrumental']=h['PHOTZP']-2.5*np.log10(b.flux.where(b.flux>0))-h['APCOR3']
    return b
def local(r,d):
    v=vec(r.ra,r.dec)
    q=d.copy()
    q['east'],q['north']=(AS*(vec(q.ra,q.dec)-v)@basis(v)[:2].T).T
    q['gap']=np.hypot(q.east,q.north)
    return q.sort_values('gap')
def footprint(r):
    raw=fetch(r)
    with fits.open(io.BytesIO(raw)) as f:
        h=f[0].header
        assert h['FILTER']==r.filter and abs((h['MJD-OBS']+h['MJD-END'])/2-r.mjd)<.00005
        q=local(r,read_chip(f,int(r.ccd)))
        if q.gap.min()>180:
            q=local(r,pd.concat([read_chip(f,j) for j in range(1,len(f))],ignore_index=True))
        chip=int(q.chip.iloc[0])
        x=q[q.chip==chip].nsmallest(55,'gap')
        u=np.c_[np.ones(len(x)),x.east,x.north]
        y=x[['x','y']].values
        a=np.linalg.lstsq(u,y,rcond=None)[0]
        p=a[0]
        margin=min(*p,*(2048-p))
        scatter=np.median(norm(u@a-y))
        good=margin>120 and scatter<1.5 and x.gap.max()<250
        meta=dict(row=r.row,target=r.target,mjd=r.mjd,ra=r.ra,dec=r.dec,dp_id=r.dp_id,filter=r.filter,
                  sha256=hashlib.sha256(raw).hexdigest(),pred_chip=r.ccd,ccd=chip,x0=p[0],y0=p[1],
                  scatter=scatter,margin=margin,covered=good,limit=f[chip].header.get('ABMAGLIM',np.nan),
                  epoch_start=h['MJD-OBS'],epoch_end=h['MJD-END'])
        return meta,x.assign(row=r.row,target=r.target)
def assess(a,b):
    result=[]
    rng=np.random.default_rng(315579)
    phi=rng.uniform(0,2*np.pi,1024)
    shifts=np.sqrt(rng.uniform(3.**2,24.**2,len(phi)))[:,None]*np.c_[np.cos(phi),np.sin(phi)]
    for r in a.itertuples():
        x=local(r,b[b.row==r.row].copy())
        assert x.gap.max()>25
        tree=cKDTree(x[['east','north']])
        shifted=tree.query(shifts)[0]
        y=x.iloc[0]
        result.append(dict(row=r.row,target=r.target,mjd=r.mjd,covered=r.covered,gap=y.gap,
                           sn=y.sn,flag=y.flag,mag=y.instrumental,limit=r.limit,margin=r.margin,
                           matches=sum(x.gap<.65),shifted=sum(shifted<.65)))
    u=pd.DataFrame(result)
    print(u.round(3).to_string(index=False),flush=True)
    return u
def run(limit):
    a=pd.read_csv(home/'checks.csv')
    out=[];b=[]
    for r in a.groupby('target',sort=False).head(limit).itertuples():
        f=home/'sources'/(r.dp_id.replace(':','_')+'.fits.gz')
        if not f.exists():continue
        m,d=footprint(r)
        out.append(m)
        b.append(d)
    m=pd.DataFrame(out)
    x=pd.concat(b,ignore_index=True)
    m.to_csv(home/'frames.csv',index=False)
    x.to_csv(home/'neighbors.csv.gz',index=False)
    assess(m,x)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=6)
    run(p.parse_args().limit)
