"""Recover complete historical visits and cross-predict withheld seasons."""
import numpy as np,pandas as pd
from astropy.time import Time
from fink_archive import ROOT
from sky import rows,elements,norm,vec,basis,AS
from fink_known import solve,archive,obs
from known import Catalog
from proximity import state

def datasets():
    for v in pd.read_csv(ROOT/'recoveries.csv').itertuples():
        tag=v.name.replace(' ','_')
        p=ROOT/v.cone
        d=pd.read_csv(p/(tag+'-precovery.csv'))
        close=d[d.distance<5]
        if not len(close):continue
        ids=np.sort(close.row.values)
        a=rows()
        earlier=a[ids]
        # Require the entire historical visit, including any unfit rows.
        same=(a['name']==earlier[0]['name'])&(a['code']==earlier[0]['code'])
        assert (np.flatnonzero(same)==ids).all()
        recent=obs(pd.read_csv(p/(tag+'-alerts.csv')))
        mpc=archive(v.name)
        published=mpc[mpc['mjd']<recent['mjd'].min()-120]
        s=np.load(p/(tag+'-joint.npz'))
        yield tag,p,[earlier,published,recent],s['state'],float(s['epoch'])

def compare(f,b):
    pos,cov,_=f.predict(b['mjd'],b['code'])
    v=vec(*pos.T)
    dx=AS*np.einsum('nij,nj->ni',basis(v)[:,:2],vec(b['ra'],b['dec'])-v)
    err=norm(dx)
    sig=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    return dict(rms=float(np.sqrt(np.mean(err**2))),maximum=err.max(),
           major=np.median(sig),drift=norm(dx[-1]-dx[0]),east=np.median(dx[:,0]),north=np.median(dx[:,1]))

def elements_sigma(f):
    base=elements(f.state)
    output={}
    for k,x in base.items():
        grad=[]
        for i in range(6):
            h=1.e-6 if i<3 else 1.e-10
            d=np.eye(6)[i]*h
            grad.append((elements(f.state+d)[k]-elements(f.state-d)[k])/(2*h))
        g=np.array(grad)
        output[k+'Sigma']=np.sqrt(g@f.cov@g)
    return dict(**base,**output)

def run():
    out=[]
    cat=Catalog()
    for tag,p,parts,st,epoch in datasets():
        earlier,published,recent=parts
        name=earlier['name'][0].decode().strip()
        date=Time(earlier['mjd'][0],format='mjd').iso[:10]
        print(tag,name,date,len(earlier),earlier['code'][0].decode(),flush=True)
        data=np.concatenate(parts)
        f=solve(data,st,epoch)
        el=elements_sigma(f)
        print('joint',len(data),'rms',round(f.rms,5),'max',round(norm(f.res).max(),5),
              'epoch',epoch,'years',round(np.ptp(data['mjd'])/365.25,3),flush=True)
        print('elements',{k:round(float(x),6) for k,x in el.items() if k.removesuffix('Sigma') in ('a','e','q','inc','r')},flush=True)
        print('season RMS', [round(compare(f,b)['rms'],5) for b in parts])
        for j,b in enumerate(parts):
            # Initialize at the published orbit instead of the proposed
            # extended fit, then refit all six coordinates to training only.
            k=np.flatnonzero(cat.name==tag.replace('_',' '))[0]
            assert cat.t[k]==epoch
            train=np.concatenate([x for i,x in enumerate(parts) if i!=j])
            g=solve(train,state(cat,k),epoch)
            rec=compare(g,b)
            year=Time(b['mjd'][0],format='mjd').iso[:4]
            print('omitted',year,{k:round(float(y),5) for k,y in rec.items()},flush=True)
            out.append(dict(name=tag,old=name,epoch=epoch,observations=len(data),
                 span=np.ptp(data['mjd']),joint=f.rms,year=year,training=g.rms,**rec,**el))
        times=Time(['2027-05-01','2027-06-01','2027-07-01','2027-08-01','2028-06-01']).mjd
        pos,c,_=f.predict(times,'500')
        z=np.sqrt(np.linalg.eigvalsh(c))
        print('2027 June 1',pos[1],z[1],flush=True)
        np.savez(p/(tag+'-three.npz'),epoch=epoch,state=f.state,cov=f.cov)
        pd.DataFrame(dict(mjd=times,ra=pos[:,0],dec=pos[:,1],minor=z[:,0],major=z[:,1])).to_csv(
            p/(tag+'-three.csv'),index=False)
    pd.DataFrame(out).to_csv(ROOT/'three.csv',index=False)
if __name__=='__main__':run()
