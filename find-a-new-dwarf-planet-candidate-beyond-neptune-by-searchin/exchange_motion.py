"""Test the COSMOS association for fast motion around each observation."""
from exchange_id import input_data,np,pd,AS,norm,vec,Fit,cols
from sky_bridge import detections,southern_fields
from crowded_motion import tracks,cKDTree,basis
from recover import itf
from sky import elements
from fink_tests import stamps


def check():
    w,x,f=input_data(1,5768)
    print('first five',elements(f.state),f.rms,flush=True)
    for tag,c,p in southern_fields():
        if tag not in ('s72','s76'):continue
        a=detections(p)
        u=vec(a.ra,a.dec)
        tree=cKDTree(u)
        for j in np.flatnonzero(a.id.isin(x.id)):
            t=tracks(a,tree,u,j)
            print(tag,a.iloc[j].id,'other motion',t,flush=True)
            if t:a[a.id.isin(t['support'].split())].to_csv(w/(a.iloc[j].id+'-track.csv'),index=False)
            dt=(a.mjd-a.mjd.iloc[j])*24
            sep=AS*norm(u-u[j])
            use=(abs(dt)>.001)&(abs(dt)<4)&(sep<abs(dt)*100+1)
            q=a[use].assign(hours=dt[use],offset=sep[use],speed=sep[use]/abs(dt[use]))
            print(q.sort_values('offset').head(6).round(5).to_string(index=False),flush=True)
    raw=itf('RL00UJn')
    m=raw['mjd']
    v=vec(raw['ra'],raw['dec'])
    xy=(v-v[0])@basis(v[0])[:2].T*AS
    dt=(m-m.mean())*24.
    A=np.column_stack([np.ones(len(dt)),dt])
    model=np.linalg.lstsq(A,xy,rcond=None)[0]
    rd=f.predict(m,'X05')[0]
    expected=vec(*rd.T)
    velocity=np.linalg.lstsq(A,(expected-v[0])@basis(v[0])[:2].T*AS,rcond=None)[0][1]
    print('RL00UJn',len(m),'time',np.ptp(dt),'velocity',model[1],'speed',norm(model[1]),
          'RMS',np.sqrt(np.mean(norm(xy-A@model)**2)),'predicted',velocity,norm(velocity),flush=True)
    pd.DataFrame(dict(mjd=m,ra=raw['ra'],dec=raw['dec'],east=xy[:,0],north=xy[:,1],sep=AS*norm(v-expected))).to_csv(w/'itf-test.csv',index=False)
    h=pd.read_csv(w/'rubin.csv').iloc[2]
    pos=dict(id='R'+str(int(pd.read_csv(w/'rubin.csv')['r:diaSourceId'][2])),station='X05',
             mjd=h.mjd,ra=h['r:ra'],dec=h['r:dec'],V=31.4-2.5*np.log10(h['r:psfFlux'])+.72)
    d=pd.concat([x,pd.DataFrame([pos])],ignore_index=True).sort_values('mjd')
    print('six',d.round(5).to_string(index=False),flush=True)
    q=Fit(d.mjd.values,d.station.values.astype('S3'),d.ra.values,d.dec.values,
          np.where(d.station.values=='X05',.15,.2),epoch=f.epoch,limits=(51000,63200)).solve(f.state)
    print('six fit',q.rms,elements(q.state),'max',max(norm(q.res)),flush=True)
    d.assign(epoch=q.epoch,**dict(zip(cols,q.state))).to_csv(w/'six.csv',index=False)
    s=stamps([k[1:] for k in d[d.station=='X05'].id])
    s.to_csv(w/'stamps.csv',index=False)
    print(s.to_string(index=False),flush=True)


if __name__=='__main__':check()
