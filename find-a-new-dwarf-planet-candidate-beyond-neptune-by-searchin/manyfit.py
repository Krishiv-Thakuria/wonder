"""Validate the second trajectory against unused years and edge exposures."""
from prediction import fit
from sky import DATA,AS,vec,norm,elements
from pixels import project
from validate import samples
from catalog_check import angles
from second import link
import numpy as np,pandas as pd
from astropy.time import Time

def observations():
    _,a=link()
    x=pd.DataFrame(dict(ra=a['ra'],dec=a['dec'],mjd=a['mjd'],id=a['name'].astype(str),sigma=.18))
    y=pd.concat([pd.read_csv(DATA/n) for n in ['calibrated.csv','detectors.csv']],ignore_index=True)
    y=y.sort_values('mjd')
    if y.id.duplicated().any():raise ValueError('repeated observation')
    print(y[['id','mjd','sn','east','north','err_e','err_n','offset','sigmax','exceed']].round(4).to_string(index=False))
    # No radial residual cut. Keep positive fixed detections, assigning
    # extra uncertainty for calibration and low S/N centroid bias.
    y=y[(y.sn>=5)&np.isfinite(y.ra)&np.isfinite(y.dec)].copy()
    y['sigma']=np.hypot(.10,np.maximum(y.err_e,y.err_n))
    d=pd.concat([x,y[x.columns]],ignore_index=True)
    d['code']='W84'
    d['year']=np.array([t.year for t in Time(d.mjd.values,format='mjd').datetime])
    return d

def train(x):
    return fit(x,.08,epoch=56500.,radius=47.)

def errors(f,b):
    p,c,_=f.predict(b.mjd.values,'W84')
    q=norm(vec(*p.T)-vec(b.ra.values,b.dec.values))*AS
    return q,np.sqrt(np.linalg.eigvalsh(c)[:,1])

def report():
    d=observations()
    d.to_csv(DATA/'gct-positions.csv',index=False)
    f=train(d)
    print('n',len(d),'chi2',f.chi2,'dof',2*len(d)-6,'RMS',f.rms)
    print(pd.DataFrame(dict(fit=elements(f.state),sigma=samples(f.state,f.cov).std())).round(6))
    for yr in sorted(d.year.unique()):
        g=train(d[d.year!=yr])
        diff,sigma=errors(g,d[d.year==yr])
        print('omit',yr,len(diff),'rms',round(np.mean(diff**2)**.5,4),'worst',round(max(diff),4),
              'largest formal major sigma',round(max(sigma),4),flush=True)
    g=train(d[d.year<2019])
    q,s=errors(g,d[d.year>=2019])
    print('after 2018',q.round(4),s.round(4))
    # The 2021 chips have only a few pixels to spare and one has
    # a strong edge bias. They are withheld even from the final fit.
    edge=pd.read_csv(DATA/'edge.csv')
    diff,sigma=errors(f,edge)
    print('edge later-year test',diff.round(4),'formal sigma',sigma.round(4))
    d1,d2=edge.iloc[0],edge.iloc[1]
    delta=project(edge[['ra','dec']].values[1:],[d1.ra,d1.dec])[0]
    pred=f.predict(edge.mjd.values,'W84')[0]
    print('edge separation vs expected',delta,project(pred[1:],pred[0])[0])
    dates=['2026-12-15','2027-02-15','2027-03-15','2027-04-15','2028-03-15']
    rd,c,_=f.predict(Time(dates).mjd,'500')
    print(pd.DataFrame(dict(date=dates,ra=rd[:,0],dec=rd[:,1],major=np.sqrt(np.linalg.eigvalsh(c)[:,1]))))
    angles(f)
    np.savez(DATA/'gct-final.npz',state=f.state,cov=f.cov)
    return f

if __name__=='__main__':report()
