"""Test for still earlier seasons in the individual NOIRLab Source Catalog measurements."""
from vst_earlier import *
from north_fields import all_visits
from survey_api import nsc
from scipy.interpolate import CubicSpline

home=ROOT/'oldrub'
bands={**offset,'VR':.08}


def plan():
    home.mkdir(exist_ok=True)
    a=all_visits()
    a['mid']=a.mjd+a.exptime/172800.
    t=a.mid.to_numpy()
    dates=np.arange(int(t.min())-2,int(t.max())+3)
    o=earth(dates)
    sky=vec(a.ra,a.dec)
    parts=[]
    for label,g,V in trials():
        at=g.g.integrate(g.state,g.epoch,t.min()-5,g.epoch+2)
        v=at(dates)[:,:3]-o
        v=at(dates-norm(v)/C)[:,:3]-o
        delta=AS*norm(CubicSpline(dates,unit(v))(t)-sky)
        b=a[delta<1.22*3600].copy()
        if not len(b):continue
        pred,c,r=g.predict(b.mid.values,'W84')
        b['lon'],b['lat']=pred.T
        b['sig'],b['minor']=np.sqrt(np.linalg.eigvalsh(c))[:,::-1].T
        b['c00'],b['c01'],b['c11']=c[:,0,0],c[:,0,1],c[:,1,1]
        b['margin']=b.depth95+b['filter'].map(bands)-V
        b['V']=V
        b['name']=label
        b['dist']=delta[delta<1.22*3600]/3600
        print(label,len(b),b.mid.astype(int).nunique(),'close',sum(b.sig<100),'deep',sum((b.margin>0)&(b.sig<100)),
            'best',round(b.margin.max(),2),'sigma',round(b.sig.min(),2),flush=True)
        parts.append(b)
    pd.concat(parts,ignore_index=True).sort_values(['name','mjd']).to_csv(home/'plan.csv',index=False)


if __name__=='__main__':plan()
