"""Profile two Sloan dates, test all other scans, then try the whole MPC ITF."""
from stripe_pairs import *
from sky import dtype,elements
from anchors import Arc
from season_fifth import predict,negative
from all_fourth import catalog
from scipy.spatial import cKDTree
import subprocess


def grid(d,n=1450,nv=43):
    a=np.zeros(len(d),dtype=dtype)
    a['code']=b'645'
    for key in ['mjd','ra','dec']:a[key]=d[key]
    arc=Arc(a)
    z=np.geomspace(28.,256.,n)
    vz=np.linspace(-1,1,nv)[:,None]*np.sqrt(2*SYSTEM/z)
    b,c,res=arc.profile(z,vz)
    s=b[negative(b)]
    if not len(s):return arc,s
    t=d.mjd.to_numpy()
    xy=basis(vec(d.ra,d.dec))[:,:2]
    rate=[]
    for w in [-.005,.005]:
        u=predict(s,tdb(t+w)-arc.epoch,observer(t+w,site))[0]
        rate.append(np.einsum('sij,nsj->nsi',xy,u))
    v=(rate[1]-rate[0])*AS/.24
    mis=norm(v-d[['rowv','colv']].values*150.)
    take=mis.max(axis=1)<1.8
    s=s[take]
    if not len(s):return arc,s
    score=norm(mis[take])
    distance=norm(s[:,:3])
    k=score.argmin()
    print('valid',len(s),'distance',np.round([distance.min(),distance[k],distance.max()],3),
          'mis',round(score[k],3),'elements',{x:round(float(y),3) for x,y in elements(s[k]).items()},flush=True)
    return arc,s


def find(i,itf):
    w=out/f'{i:03d}'
    rec=json.loads((folder/f'{i:03d}'/'stats.json').read_text())
    field=rec['ra'],rec['dec'],rec['radius']
    pool=prepare(best(*field))
    x=pd.read_csv(w/'pairs.csv')
    for k,r in x.iterrows():
        d=pool[pool.id.isin([r['first'],r['last']])]
        assert len(d)==2
        arc,st=grid(d)
        if not len(st):continue
        nearby=pool[~pool.run.isin(d.run)&(abs(pool.r-d.r.mean())<1.3)]
        hits=[]
        for run,q in nearby.groupby('run'):
            t=np.array([q.mjd.median()])
            pos=predict(st,tdb(t)-arc.epoch,observer(t,site))[0][:,0]
            v=vec(q.ra,q.dec)
            dist,idx=cKDTree(pos).query(v)
            for j in np.flatnonzero(dist*AS<12.):
                src=q.iloc[j]
                t=np.array([src.mjd])
                pred=predict(st,tdb(t)-arc.epoch,observer(t,site))[0][:,0]
                sep=AS*norm(pred-v[j])
                h=sep.argmin()
                hits.append(dict(pair=k,run=run,id=src.id,mjd=src.mjd,sep=sep[h],r=src.r,dist=norm(st[h,:3]),state=h))
        print('tile',i,k,'scans',nearby.run.nunique(),'rows',len(nearby),'close',len(hits),flush=True)
        if hits:
            m=pd.DataFrame(hits).sort_values('sep')
            print(m.head(4).round(4).to_string(index=False),flush=True)
            m.to_csv(w/f'possible-{k}.csv',index=False)
        if itf:
            binary=w/'all'
            subprocess.run(['c++','-std=c++17','-O3','all_fourth.cpp','-o',binary],check=True)
            t0,t1=d.mjd.values
            a=np.column_stack([st,np.broadcast_to([arc.epoch,t0,t0,t1],(len(st),4))])
            a.astype('f8').tofile(w/'states.bin')
            path=w/f'candidate-{k}.csv'
            subprocess.run([binary,catalog(),w/'states.bin',path,'10'],check=True)
            u=pd.read_csv(path)
            print('extra measurements',len(u),'unique',u.row.nunique(),flush=True)
            if len(u):
                from sky import rows
                v=rows()[u.row.values]
                for col in ['code','name']:u[col]=np.char.strip(v[col].astype(str))
                for col in ['mjd','ra','dec','mag']:u[col]=v[col]
                u.sort_values('sep').to_csv(w/f'archive-{k}.csv',index=False)
                print(u.sort_values('sep').drop_duplicates('name').head(6).round(4).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ids',nargs='+',type=int)
    p.add_argument('--itf',action='store_true')
    a=p.parse_args()
    for i in a.ids:find(i,a.itf)
