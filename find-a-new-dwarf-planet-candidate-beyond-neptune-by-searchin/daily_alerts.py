"""Test fresh MPC short arcs against the Virgo-region Rubin alert stream."""
from daily_designations import *
from rubin_brighter import request,fetch,Time,SimpleNamespace
from sky import elements
import requests
targets=['2026 DA87','2026 DB87','2026 DX86','2026 DZ86','2026 DY86']
def predict(name,old,z,d):
    g=Fit(old.mjd,old.code,old.ra,old.dec,.15,epoch=z.epoch,limits=(61000.,61255.)).solve(z[cols].to_numpy(float))
    if d is None:return g
    t,ix=np.unique(d.utc,return_inverse=True)
    pos,c,_=g.predict(t,'X05')
    a=d.copy()
    a['resid']=AS*norm(vec(*pos.T)[ix]-vec(d.ra,d.dec))
    a['unc']=np.sqrt(np.linalg.eigvalsh(c)[:,1])[ix]
    a['existed']=False
    if (old.code=='X05').any():
        a['existed']=np.min(abs(d.utc.to_numpy()[:,None]-old.loc[old.code=='X05','mjd'].values),axis=1)<.00006
    result=a[a.resid<np.maximum(1.35,4*a.unc)].copy()
    print(name,len(old),round(g.rms,3),'r',round(elements(g.state)['r'],2),'alerts',len(a),'matches',len(result),'repeat',sum(result.existed),'within .5',sum(result.resid<.5),flush=True)
    return result
def run():
    states=pd.read_csv(root/'states.csv').set_index('label')
    errors=0
    for k,name in enumerate(targets):
        if (ROOT/'halt').exists() or (root/'stop').exists():break
        z=states.loc[name]
        key=name.replace(' ','_')
        old=pd.read_csv(root/f'{key}-old.csv',dtype={'code':str})
        g=predict(name,old,z,None)
        x,y=g.predict([61095.25],'X05')[0][0]
        sql=request(SimpleNamespace(ra=x,dec=y,mjd=61145.),.152)
        sql=sql.replace('l.psfflux>620','l.psfflux>130')
        print('query',name,x,y,flush=True)
        try:
            b=fetch(sql)
            if len(b):
                b=b[(~b.isnegative)&(~b.isdipole)].copy()
                b['utc']=Time(b.mjd.to_numpy(),format='mjd',scale='tai').utc.mjd
                b['mag']=31.4-2.5*np.log10(b.psfflux)
                b['V']=b.mag+b.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
                r=predict(name,old,z,b)
                if len(r):
                    r.to_csv(root/f'{key}-alerts.csv',index=False)
                    print(r[['utc','V','resid','unc','existed']].round(4).head(4).to_string(index=False),flush=True)
            errors=0
        except (requests.RequestException,ValueError) as e:
            print(type(e).__name__,str(e)[:95],flush=True)
            errors+=1
            if errors>1 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        if k+1<len(targets):time.sleep(55+errors*63)
if __name__=='__main__':run()
