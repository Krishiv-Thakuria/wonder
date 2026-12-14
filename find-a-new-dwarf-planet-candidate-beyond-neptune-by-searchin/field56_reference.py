"""Predict both field 56 clusters using only independent dates."""
import pandas as pd,numpy as np
from field56_check import sample,out
from survey_extend import Catalog,archive,state,solve,rms
from sky import AS,vec,norm


def run():
    cat=Catalog()
    a=pd.read_csv(sample)
    out.mkdir(exist_ok=True,parents=True)
    for name,d in a.groupby('catalog'):
        old=archive(name)
        index=np.flatnonzero(cat.name==name).item()
        diff=abs(d.mjd.values[:,None]-old['mjd'])
        a.loc[d.index,'seconds']=diff.min(axis=1)*86400
        keep=diff.min(axis=0)>.5
        print(name,'public positions',len(old),'earliest',old['mjd'].min(),'latest',old['mjd'].max(),
              'same exposure within 5s',sum(diff.min(axis=1)*86400<5),'independent',sum(keep),flush=True)
        f=solve(old[keep],state(cat,index),cat.t[index])
        sky,cov,_=f.predict(d.mjd.values,'W84')
        err=AS*norm(vec(*sky.T)-vec(d.ra,d.dec))
        a.loc[d.index,'independent']=err
        a.loc[d.index,'sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        print('prior rms',f.rms,'test rms',rms(err),'maximum',err.max(),'sigma',a.loc[d.index,'sigma'].max())
        print(a.loc[d.index,['id','mjd','seconds','independent']].round(4).to_string(index=False))
    a.to_csv(out/'reference.csv',index=False)


if __name__=='__main__':run()
