"""Find a fourth night for the Gaia and ground-based solutions, then refit all positions."""
from gaia_pivot import *
from dad_four import augment,rows,matrices,Rapid,seasons,elements,cols
from all_fourth import catalog
import subprocess

def find():
    d,n=sample()
    t=d.mjd.to_numpy()
    binary=store/'find'
    seeds=store/'proposals.bin'
    with seeds.open('wb') as fp:
        for b in pd.read_csv(store/'triples.csv.gz',chunksize=30000):
            idx=b[['i','j','k']].to_numpy()
            assert (idx[:,1]<n).all() and (idx[:,[0,2]]>=n).all()
            np.column_stack([b[cols+['epoch']],t[idx]]).astype('f8').tofile(fp)
    print('find',seeds.stat().st_size//80,flush=True)
    subprocess.run(['c++','-O3','-std=c++17','all_fourth.cpp','-o',binary],check=True)
    subprocess.run([binary,catalog(),seeds,store/'hits.csv','7','both'],check=True)


def candidates():
    d,n=sample()
    h=pd.read_csv(store/'hits.csv').sort_values('sep')
    ids=np.sort(h.seed.unique())
    chunks=[]
    for b in pd.read_csv(store/'triples.csv.gz',chunksize=30000):
        k=b.index.isin(ids)
        if k.any():chunks.append(b[k])
    if not chunks:return
    seeds=pd.concat(chunks)
    idx=seeds[['i','j','k']].values
    obs=rows()
    order=np.load(DATA/'obsid.npy')
    labels={}
    keep=[]
    for k in np.unique(idx):
        p=d.iloc[k]
        if k<n:
            labels[k]=['G'+str(k)]
            keep.append((labels[k][0],p.mjd,p.ra,p.dec,'500',p.mag,p['name']))
        else:
            rr=order[int(p.start):int(p.start+p.n)]
            labels[k]=['I'+str(i) for i in rr]
            keep.extend([('I'+str(i),r['mjd'],r['ra'],r['dec'],r['code'].decode(),r['mag'],r['name'].decode().strip()) for i,r in zip(rr,obs[rr])])
    obs0=pd.DataFrame(keep,columns=['id','mjd','ra','dec','code','mag','name'])
    m,more=augment(obs,obs0,h.row.unique())
    j0=dict(zip(m.id,m.index))
    mat,wt=matrices(m)
    for k in np.unique(idx[:,1]):
        j=j0[labels[k][0]]
        mat[j,1:4]=d.iloc[k][['x_gaia','y_gaia','z_gaia']].values.astype(float)
        wt[j]=1/.37
        m.loc[j,'code']='Gaia'
    f=Rapid(10.,'gaia')
    solved=[]
    rec=[]
    used=set()
    print('matches',len(h),'seeds',len(seeds),'visits',len(set(more.values())),flush=True)
    for z in h.itertuples():
        if not more[z.row]:continue
        a=seeds.loc[z.seed]
        i,j,k=map(int,a[['i','j','k']])
        old=labels[i]+labels[j]+labels[k]
        other=['I'+str(u) for u in more[z.row]]
        ix=np.array([j0[u] for u in old+other])
        tag=tuple(sorted(ix))
        if tag in used:continue
        used.add(tag)
        q=m.iloc[ix]
        t=q.mjd.to_numpy()
        y=a[cols].values.astype(float)
        try:
            p=norm(f.evaluate(y,a.epoch,mat[ix[len(old):]])[:,:,0])
            s,r=f.fit(y,a.epoch,mat[ix],len(ix),wt[ix])
        except (ValueError,np.linalg.LinAlgError):continue
        e=elements(s)
        rms=np.sqrt(np.mean(r*r))
        count=len(np.unique(seasons(t,d.ra.iloc[j])))
        ok=rms<.47 and max(r)<1.25 and e['a']>0 and e['q']>9 and e['r']>29.5 and count>=3
        solved.append(dict(seed=z.seed,extra=z.row,gaia=j,span=np.ptp(t),n=len(q),seasons=count,ok=ok,rms=rms,worst=max(r),
            held=max(p),V=d.mag.iloc[j],H=d.mag.iloc[j]-10*np.log10(e['r']),epoch=a.epoch,**e,**dict(zip(cols,s))))
        if ok:rec.append(q.assign(seed=z.seed,extra=z.row,error=r))
    a=pd.DataFrame(solved)
    print('unique',len(used),'converged',len(a),'passes',len(rec),flush=True)
    if len(a):
        a.to_csv(store/'fits.csv',index=False)
        print(a[a.ok].sort_values('rms').head(10)[['gaia','seed','extra','r','q','H','rms','held','seasons']].round(3).to_string(index=False))
    if rec:pd.concat(rec,ignore_index=True).to_csv(store/'observed.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    a=p.parse_args()
    stop=time.monotonic()+60*a.minutes
    while not (store/'counts.json').exists():
        if (ROOT/'halt').exists() or time.monotonic()>=stop:raise SystemExit('no completed search')
        time.sleep(30)
    if not (store/'hits.csv').exists():find()
    candidates()
