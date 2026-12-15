"""Conditional recovery through the mixed-station geometric and two-body cuts."""
from exchange import build,screen,combined,fit,folder,keys
from sky import vec,basis,norm,unit,AS,observer,tdb,SYSTEM,lonlat
from season_fifth import predict
import pandas as pd,numpy as np,time,argparse


def benchmark(n=128):
    lib=build()
    w=folder/'sensitivity'
    w.mkdir(exist_ok=True)
    rng=np.random.default_rng(786530)
    center=(245.,-24.)
    frame=basis(vec(*center))
    result=[]
    for radius in [56,70,100,140,250,500]:
        for separation in [2.,10.,40.,90.]:
            # Deliberately apply the same scheduling model to each radius.
            recent=rng.uniform(61105,61217,n)
            past1=rng.uniform(57400,58600,n)
            past2=rng.uniform(56400,57000,n)
            dates=np.column_stack([recent,recent+separation,past1,past2])
            st=np.tile(['X05','X05','W84','W84'],(n,1))
            obs=observer(dates.ravel(),st.ravel()).reshape(n,4,3)
            t=tdb(dates)
            angles=rng.uniform(0,2*np.pi,n)
            # Uniform orientation at zero radial velocity and circular speed.
            # Draw coordinates at the earlier Rubin date.
            r=np.tile(frame[2]*radius,(n,1))
            v=np.sqrt(SYSTEM/radius)*(np.cos(angles[:,None])*frame[0]+np.sin(angles[:,None])*frame[1])
            p=predict(np.column_stack([r,v]),t-t[:,0,None],obs)[0]
            noise=rng.normal(size=(n,4,2))*np.array([.10,.10,.15,.15])[None,:,None]
            measured=unit(p+np.einsum('ntij,nti->ntj',basis(p)[:,:,:2],noise)/AS)
            ra,dec=lonlat(measured)
            trials=[];samples=[]
            pair=possible=linked=0
            for k in range(n):
                z=pd.DataFrame(dict(ra=ra[k],dec=dec[k],mjd=dates[k],id=[str(k)+'_'+str(j) for j in range(4)],
                                    V=np.full(4,21.),tile=['rubin','rubin','old','old']))
                tab,buf=combined(z.iloc[:2],z.iloc[[3,2]],center)
                a,c=screen(lib,buf,2,0,1,w,175.)
                pair+=int(c[0]>0)
                possible+=int(c[3]>0)
                if not len(a):continue
                a[keys]+=4*len(samples)
                samples.append(tab)
                trials.append(a)
            if trials:
                a=fit(pd.concat(trials,ignore_index=True),pd.concat(samples,ignore_index=True),center)
                linked=len(a)
            row=dict(au=radius,gap=separation,simulated=n,paired=pair,admissible=possible,
                     profiled=len(trials),refined=linked)
            result.append(row)
            print(*row.values(),flush=True)
    pd.DataFrame(result).to_csv(w/'sensitivity.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=128)
    benchmark(p.parse_args().n)
