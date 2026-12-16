"""Try matching several different candidate nights to a short catalog arc."""
from decam_angulargraph import *
from canfind_identify import make,compare
from contextlib import redirect_stdout
import io
def identify(i,ks,name):
    w=work/str(i)
    groups=pd.read_csv(w/'groups.csv').set_index('k')
    z=points(w,all_visits())
    c=Catalog()
    for k in ks:
        y=z[z.objectid.isin(groups.loc[k].ids.split())].assign(track=k)
        p=w/('match-'+name.replace(' ','-'))
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        old=next(p.glob('*/arc.csv'),None)
        d=p/str(k)
        if old and not (d/'arc.csv').exists():
            import shutil
            d.mkdir(exist_ok=True)
            shutil.copyfile(old,d/'arc.csv')
        dest=make(name,k,c,y,p)
        print('candidate',k,len(y),flush=True)
        try:
            old,f,x=compare(dest)
            print('elements',elements(f.state))
        except (ValueError,np.linalg.LinAlgError) as e:print(str(e)[:150],flush=True)
if __name__=='__main__':
    identify(1007,[2,3,5],'2026 GO22')
    time.sleep(72)
    identify(1004,[1],'2015 HD195')
