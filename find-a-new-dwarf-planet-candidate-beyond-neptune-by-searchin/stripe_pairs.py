"""Find independent pairs whose drift-scan rates match their multi-day motion."""
from stripe_scan import folder,best,prepare,np,pd,ROOT,time,json,argparse,vec,norm,AS
from sky import basis,observer,unit,SYSTEM,tdb,dot
from known import Catalog

site='645'
out=folder/'pairs'


def measurable(d):
    # Photometric cuts only on the discovery pair. Preserve the faint rows
    # and sources with no recorded velocity for the independent search.
    return d[(d.v>.35)&(d.v<6.8)&(d.err<.16)&(d.r<22.15)&
        (d.g-d.r).between(-.65,2.0)&(d.r-d.i).between(-.50,1.15)].copy().reset_index(drop=True)


def paired(d,center):
    x=measurable(d)
    print('start',len(d),'measurable',len(x),flush=True)
    frame=basis(vec(*center))
    t=x.mjd.values
    obs=observer(t,site)@frame.T
    dv=(observer(t+.01,site)-observer(t-.01,site))@frame.T/.48
    u=vec(x.ra,x.dec)@frame.T
    h=u[:,:2]/u[:,2:]
    z=obs[:,:2]-h*obs[:,2:]
    w=dv[:,:2]-h*dv[:,2:]
    mag=x.r.values
    color=(x.g-x.i).values
    rows=[]
    measured=x[['rowv','colv']].values*150
    stats=[0,0,0,0]
    for i in range(len(x)):
        j=np.flatnonzero((t>t[i]+.75)&(t<t[i]+117)&(abs(mag-mag[i])<.65)&(abs(color-color[i])<.65))
        if not len(j):continue
        stats[0]+=len(j)
        dt=t[j]-t[i]
        rel=h[j]-h[i]
        base=z[j]-z[i]
        g=np.clip(-dot(rel,base)/dot(base,base),1./230,1./28.)
        ok=(norm(rel+g[:,None]*base)<(1.35*np.sqrt(2*SYSTEM)*g**1.5*dt+2/AS))&(norm(rel)*AS>2.)
        stats[1]+=sum(ok)
        for k,b in zip(j[ok],g[ok]):
            # Test an interval spanning the bound-orbit speed allowance.
            gamma=np.linspace(max(.002,b*.62),min(.037,b*1.50),120)
            velocity=((h[k]-h[i])+gamma[:,None]*(z[k]-z[i]))/((t[k]-t[i])*24)
            valid=norm(velocity)<1.12*np.sqrt(2*SYSTEM)*gamma**1.5/24+1.3/AS/((t[k]-t[i])*24)
            if not valid.any():continue
            stats[2]+=1
            gamma=gamma[valid]
            velocity=velocity[valid]
            rates=(velocity[:,None,:]-gamma[:,None,None]*w[[i,k]])*AS
            mismatch=norm(rates-measured[[i,k]])
            q=np.argmin(norm(mismatch))
            if max(mismatch[q])>1.6:continue
            stats[3]+=1
            rows.append(dict(first=x.id[i],last=x.id[k],mjd=t[i],days=t[k]-t[i],r=1/gamma[q],
                nearest=1/gamma.max(),farthest=1/gamma.min(),first_rate=mismatch[q,0],last_rate=mismatch[q,1],
                score=norm(mismatch[q]),delta=abs(mag[k]-mag[i]),color=abs(color[k]-color[i]),
                H=(mag[i]+mag[k])/2+.30+10*np.log10(gamma[q]),ra=x.ra[i],dec=x.dec[i]))
    return pd.DataFrame(rows),stats


def runone(p,cat):
    meta=json.loads(p.read_text())
    i=meta['tile']
    field=meta['ra'],meta['dec'],meta['radius']
    w=out/f'{i:03d}'
    w.mkdir(exist_ok=True,parents=True)
    x=prepare(best(*field))
    a,stats=paired(x,field[:2])
    print('tile',i,stats,flush=True)
    if len(a):
        a=a.sort_values('score')
        a[['object','sep']]=[cat.near(v.mjd,site,v.ra,v.dec,1)[0] for v in a.itertuples()]
        a.to_csv(w/'pairs.csv',index=False)
        print(a[['mjd','days','r','score','H','delta','object','sep']].head(6).round(4).to_string(index=False),flush=True)
        use=x[x.id.isin(set(a['first'])|set(a['last']))]
        use.to_csv(w/'sources.csv',index=False)
    (w/'stats.json').write_text(json.dumps(dict(tile=i,kept=len(x),counts=[int(k) for k in stats])))


def run(minutes):
    end=time.monotonic()+minutes*60
    cat=Catalog()
    while True:
        for p in sorted(folder.glob('???/stats.json')):
            if (out/p.parent.name/'stats.json').exists():continue
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            runone(p,cat)
        if time.monotonic()>end:break
        time.sleep(45)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
