"""Search at lower flux for further observations of the clean December trails."""
from rubin_focus import *
from rubin_overnight import get
from sky import unit,lonlat
from known import Catalog

def get_full(tag):
    if tag==5:return query(149.43,2.14,.19,61375.,260)
    if tag==3:return query(149.69,3.06,.19,61375.,260)
    raise ValueError(tag)

def find(tag):
    x=get_full(tag)
    y=pd.read_csv(area/'recent-positions.csv.gz')
    names=y[y.oid.isin([1,3] if tag==3 else [5])].dia.unique()
    s=x[x.oid.isin(names)]
    center=unit(vec(s.ra,s.dec).mean(axis=0))
    print('names',names,'positions',len(s),'visits',s.visit.nunique(),flush=True)
    print(s.groupby([s.utc.astype(int),s.band]).mag.agg(['median','size','std']),flush=True)
    if tag==3:
        a=arc(s)
        a.sig[:]=.125
        st,l,rms,lo,hi=a.grid()
        print('grid',rms,lo,hi,elements(st),flush=True)
        st=profile(a)
        from season_fifth import predict
    else:
        row=pd.read_csv(area/'recent-motion.csv').set_index('track').loc[5]
    other=x[~x.oid.isin(names)]
    z=[]
    for day,d in other.groupby(other.utc.astype(int)):
        u=vec(d.ra,d.dec)
        t=d.utc.to_numpy()
        if tag==3:
            v=tdb(t)
            o=observer(t,'X05')
            k=len(d)//2
            p=predict(st,v[k:k+1]-a.epoch,o[k:k+1])[0][:,0]
            gap=cKDTree(p).query(u)[0]*AS
            for j in np.flatnonzero(gap<40):
                pts=predict(st,v[j:j+1]-a.epoch,o[j:j+1])[0][:,0]
                gap[j]=min(AS*norm(pts-u[j]))
        else:
            xy=AS*(u-vec(row.ra,row.dec))@basis(vec(row.ra,row.dec))[:2].T
            gap=norm(xy-(t-row.mjd)[:,None]*24*np.array([row.vx,row.vy]))
        d=d.assign(miss=gap)
        print(day,len(d),round(min(gap),3),'inside',sum(gap<10),flush=True)
        z.append(d.nsmallest(3,'miss'))
    y=pd.concat(z,ignore_index=True)
    print(y.nsmallest(12,'miss')[['oid','utc','ra','dec','V','band','miss','ssobjectid','templateflux']].round(5).to_string(index=False),flush=True)
    s.to_csv(area/f'dec-{tag}.csv',index=False)
    y.to_csv(area/f'dec-{tag}-extra.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',type=int)
    find(p.parse_args().tag)
