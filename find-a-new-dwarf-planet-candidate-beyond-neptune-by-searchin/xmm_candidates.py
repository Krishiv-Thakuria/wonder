"""Compare compact arcs in the low-flux XMM-LSS scan with known or isolated sources."""
from xmm_survey import output
from xmm_verify import diameter,update,saved,state
from xmm_prior import *
def unpack(root=output,final=19):
    claimed=set()
    pool=[]
    for folder in sorted(root.glob('???-?')):
        if not (folder/'fits.csv').exists() or int(folder.name[:3])>=final:continue
        d=pd.read_csv(folder/'visits.csv.gz')
        for _,r in pd.read_csv(folder/'fits.csv').iterrows():
            a=d[d.case==r.case].sort_values('utc').reset_index(drop=True)
            pool.append((folder.name,r,a))
    for label,r,d in sorted(pool,key=lambda v:-len(v[-1])):
        ids=set(d.measurement_id)
        if len(ids&claimed)>len(ids)*.4:continue
        claimed.update(ids)
        yield label,r,d

def near(cat,d,n=2):
    result={}
    for pos in [0,len(d)//2,len(d)-1]:
        v=d.iloc[pos]
        for nm,gap in cat.near(v.utc,'X05',v.ra,v.dec,n):
            if nm in result:continue
            j=np.flatnonzero(cat.name==nm).item()
            result[nm]=dict(name=nm,epoch=cat.t[j],**dict(zip(cols,state(cat,j))))
    return pd.DataFrame(result.values())

def compare(b,d):
    results=[]
    for _,z in b.iterrows():
        f=Fit(d.utc,'X05',d.ra,d.dec,.15,epoch=z.epoch)
        p=f.evaluate(z[cols].to_numpy(float),f.t,f.obs)[0]
        diff=AS*norm(p-f.v)
        results.append((z['name'],min(diff),max(diff)))
    return min(results,key=lambda u:u[1])

def tag(name,r):
    return name+'-'+str(int(r.case))
def search(final,old):
    cat=update()
    for name,r,d in unpack(final=final):
        label=tag(name,r)
        b=near(cat,d)
        nm,lo,hi=compare(b,d)
        g=force(d,r)
        print('solution',label,len(d),r.days,round(np.ptp(d.utc),3),nm,round(lo,3),round(hi,3),round(r.r,3),'RMS',round(g.rms,3),flush=True)
        diameter(g,d)
        if old and lo>1.0 and r.days>=4:
            g.g=Gravity(49295.,61415.)
            z=candidates(g,rows())
            print('prior',label,len(z),flush=True)
            if len(z):
                z.to_csv(output/f'prior-{label}.csv',index=False)
                repeat(z,g,d)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=19)
    p.add_argument('--old',action='store_true')
    a=p.parse_args()
    search(a.stop,a.old)
