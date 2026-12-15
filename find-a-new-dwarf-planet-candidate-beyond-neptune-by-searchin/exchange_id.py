"""Check each telescope with the correct observer and without mixing the archives."""
import argparse,time
from exchange_follow import dest,pd,np,Fit,cols,vec,AS,norm,folder
from known import Catalog,intersections
from season_identify import lookup,hits


def input_data(i,trial):
    w=dest/f'{i:03d}'
    q=pd.read_csv(w/'fits.csv')
    r=q[q.trial==trial].iloc[0]
    x=pd.read_csv(w/'positions.csv').set_index('id').loc[r.ids.split()+[r.extra]].sort_values('mjd').reset_index()
    f=Fit(x.mjd.values,x.station.values.astype('S3'),x.ra.values,x.dec.values,np.where(x.station.values=='X05',.15,.2),
          epoch=r.epoch,limits=(51000,63200)).solve(r[cols].values.astype(float))
    w=w/f'check{trial}'
    w.mkdir(exist_ok=True,parents=True)
    return w,x,f


def run(i,trial,remote):
    w,x,f=input_data(i,trial)
    print(x.round(7).to_string(index=False),flush=True)
    print('rms',f.rms,'residual',f.res,flush=True)
    cat=Catalog()
    for r in x.itertuples():print(r.id,cat.near(r.mjd,r.station,r.ra,r.dec,3),flush=True)
    a=intersections(f.state,f.epoch)
    if len(a):
        print('unlinked',len(a),a.sort_values('sep').head(10),flush=True)
        a.to_csv(w/'itf.csv',index=False)
    else:print('unlinked none',flush=True)
    if remote:
        for r in x.itertuples():
            try:print(r.id,lookup(r,w,r.station)[:345],flush=True)
            except Exception as e:print(r.id,str(e)[:120],flush=True)
            time.sleep(11)
    m=hits(x,w)
    if m:pd.DataFrame(m).to_csv(w/'foreground.csv',index=False)
    print('foreground',m,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('trial',type=int)
    p.add_argument('--remote',action='store_true')
    a=p.parse_args()
    run(a.tile,a.trial,a.remote)
