"""Test the four repeated 2018 W84 visits near 2026 TO128."""
from four_mixed import folder,all_visits
from rubin_within_prior import original,Catalog,state,cols,sources,Fit,norm,vec,AS,elements
import numpy as np,pandas as pd,argparse
from pathlib import Path
dest=Path('measurements')
label='2026 TO128'
def freeze():
    w=folder(15850)/'026'
    d=pd.read_csv(w/'positions.csv')
    b=pd.read_csv(w/'hits.csv')
    a=d[(d.id.isin(b.id[b.control==0]))&(d.ra.between(135.4,135.6))].copy()
    a=a.merge(all_visits()[['expnum','exptime','mjd']].rename(columns={'mjd':'start'}),on='expnum')
    a['mid']=a.start+a.exptime/172800.
    a.to_csv(dest/'TO128-matches.csv',index=False)
    cat=Catalog()
    j=np.flatnonzero(cat.name==label).item()
    pd.DataFrame([dict(name=label,epoch=cat.t[j],**dict(zip(cols,state(cat,j))))]).to_csv(dest/'TO128-initial.csv',index=False)
    old=original(label)
    old.to_csv(dest/'TO128-old.csv',index=False)
def combine(old,new,z,when='mjd'):
    a=new.copy()
    a['code']='W84'
    a['mjd']=a[when]
    t=pd.concat([old,a],ignore_index=True)
    return Fit(t.mjd,t.code,t.ra,t.dec,.17,epoch=z.epoch,limits=(55000.,61500.)).solve(z[cols].to_numpy(float))
def predict(f,d,when='mjd'):
    rd,c,_=f.predict(d[when].values,'W84')
    return AS*norm(vec(*rd.T)-vec(d.ra,d.dec)),np.sqrt(np.linalg.eigvalsh(c)[:,1])
def replay():
    old=pd.read_csv(dest/'TO128-old.csv',dtype={'code':str})
    z=pd.read_csv(dest/'TO128-initial.csv').iloc[0]
    d=pd.read_csv(dest/'TO128-matches.csv').sort_values('mjd')
    print('catalog',len(old),old.code.value_counts().to_dict(),np.ptp(old.mjd))
    print(d[['id','mjd','start','mid','V','expnum','filter']].to_string(index=False))
    f=combine(old,d[:0],z)
    print('catalog fit',f.rms,elements(f.state),'predicted',predict(f,d))
    for when in ['mjd']:
        g=combine(old,d[:1],z,when)
        print('after one',when,predict(g,d[1:],when)[0])
        h=combine(old,d,z,when)
        print('joint',len(old)+len(d),when,np.ptp(np.r_[old.mjd,d[when]]),h.rms,max(norm(h.res)),elements(h.state))
    return old,z,d,h
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    replay()
