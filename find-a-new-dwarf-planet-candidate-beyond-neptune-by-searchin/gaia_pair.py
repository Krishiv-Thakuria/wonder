"""Check the two independent Gaia events near RA 273 degrees."""
from gaia_transit import *
from stripe_deep import analyze
from survey_api import nsc
from sky import C

pair=[907,977]


def images(d):
    rows=[]
    for r in d.itertuples():
        if (ROOT/'halt').exists():return
        try:
            b=analyze(r,'decaps2')
            print(r.id,b.round(3).to_string(index=False),flush=True)
            if len(b):
                rows.append(b)
                pd.concat(rows,ignore_index=True).to_csv(saved/'gaia4-decaps.csv',index=False)
        except Exception as e:
            print(str(e)[:106],flush=True)
            if any(str(k) in str(e)[:10] for k in [401,403,429]):return
        time.sleep(15)


def background(d):
    cones=['q3c_radial_query(ra,dec,%.9f,%.9f,0.002)'%(r.ra,r.dec) for r in d.itertuples()]
    sql='select id,ra,dec,ndet,deltamjd,gmag,rmag,imag,zmag from nsc_dr2.object where ('+' or '.join(cones)+')'
    a=pd.read_csv(BytesIO(nsc(sql)))
    for r in d.itertuples():
        a[str(r.Index)]=AS*norm(vec(a.ra,a.dec)-vec(r.ra,r.dec))
        print('nearest',r.Index,a.nsmallest(3,str(r.Index)).round(4).to_string(index=False),flush=True)
    a.to_csv(saved/'gaia4-nsc.csv',index=False)


def line(d):
    u=vec(d.ra,d.dec)
    obs=d[['x_gaia','y_gaia','z_gaia']].values
    t=tdb(d.mjd.values)
    r=np.r_[np.arange(15,45,.001),np.arange(45,411,.01)]
    position=obs[0]+r[:,None]*u[0]
    k=dot(position-obs[1],u[1])
    drift=obs[1]+k[:,None]*u[1]-position
    v=norm(drift)/(np.ptp(t)-(k-r)/C)
    escape=np.sqrt(2*SYSTEM/norm(position))
    for margin in [0.,.6,2.,3.]:
        ok=v-margin*r/AS/np.ptp(t)<escape
        a=np.flatnonzero(ok)
        print('allowance',margin,'range interval',r[a[[0,-1]]].round(3),'barycentric',norm(position[a[[0,-1]]]).round(3))


def target():
    d=read(False).loc[pair].copy()
    d['id']=['G'+str(x) for x in pair]
    return d


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--images',action='store_true')
    p.add_argument('--nsc',action='store_true')
    a=p.parse_args()
    d=target()
    line(d)
    if a.images:images(d)
    if a.nsc:background(d)
    f=saved/'gaia4-nsc.csv'
    if f.exists():
        v=pd.read_csv(f)
        for i in pair:
            z=v.nsmallest(1,str(i)).iloc[0]
            print(i,z.id,int(z.ndet),'detections',round(z.deltamjd,1),'days',round(z[str(i)],4),'arcsec')
            assert z.ndet>=30 and z.deltamjd>1800 and z[str(i)]<.26
    m=saved/'gaia4-decaps.csv'
    if m.exists():print(pd.read_csv(m).round(3).to_string(index=False))
