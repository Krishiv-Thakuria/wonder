"""Test consequences of accepting the May residual, conditional on the 2013 summer arc."""
from decam_mayarc import *
from north_fields import all_visits
from survey_api import ROOT,write,nsc
import time
dest=directory/'future'
def solution():
    case=pd.read_csv(archive/'models.csv').query('model=="free" and radius==10').iloc[0]
    s=next(chips(204186,old))
    ra,dec=s.w.all_pix2world(np.array([[case.fit_x,case.fit_y]])+s.offset,0)[0]
    mid=forecast().set_index('expnum').loc[204186].mid
    x,u,z=individual(old/'detail',pd.read_csv(old/'visits.csv'))
    f,r=solve31(x,u,False,'equal')
    y=pd.concat([r,pd.DataFrame([dict(mjd=mid,ra=ra,dec=dec,error=.20,code='W84')])],ignore_index=True)
    return Fit(y.mjd,y.code.to_numpy(),y.ra,y.dec,y.error,epoch=f.epoch,limits=(54800.,61650.)).solve(f.state)
def forecast_all(g,ex):
    p=ex[(AS*norm(vec(ex.ra,ex.dec)-vec(269.56,-27.05))<3600*16)&(abs(ex.mjd-56454)>67)].copy()
    p['mid']=p.mjd+p.exptime/172800.
    p['day']=p.mjd.astype(int)
    rd,cov,_=g.predict(p.mid.to_numpy(),'W84')
    p['pra'],p['pdec']=rd.T
    p['minor'],p['major']=np.sqrt(np.linalg.eigvalsh(cov)).T
    p['sep']=AS*norm(vec(p.ra,p.dec)-vec(*rd.T))/3600.
    return p[p.sep<1.18].copy()
if __name__=='__main__':
    g=solution()
    p=forecast_all(g,all_visits())
    print('covered',len(p),p.day.nunique())
    print(p.sort_values('sep').groupby('day').agg({'mid':'size','expnum':'first','pra':'first','pdec':'first','minor':'first','major':'first','sep':'min','depth95':'max'}).round(4).head(16).to_string())
    dest.mkdir(exist_ok=True)
    p.to_csv(dest/'plan.csv',index=False)
