"""Independent DR3 crosschecks for all the Gaia and ITF solutions."""
from gaia_repeat import *
import shutil


def load():
    a=pd.read_csv(saved/'gaia4-orbits.csv')
    b=pd.read_csv(saved/'gaia4-observed.csv',dtype={'code':str,'name':str})
    d=read(False).loc[np.unique(a.gaia)]
    return a,b,d


def freeze():
    a=pd.read_csv(store/'fits.csv')
    a[a.ok].to_csv(saved/'gaia4-orbits.csv',index=False)
    shutil.copyfile(store/'observed.csv',saved/'gaia4-observed.csv')
    a,b,d=load()
    print(len(a),'candidates',len(d),'transits',b.code.value_counts().to_dict(),flush=True)
    if not (saved/'gaia4-stars.csv').exists():
        nearest(d,get_sky(d)).to_csv(saved/'gaia4-stars.csv',index=False)


def summary():
    a,b,d=load()
    z=pd.read_csv(saved/'gaia4-stars.csv')
    print('passes',len(a),'unique transits',len(d),'mag',d.mag.count(),'measurements',len(b))
    for rad in (.3,.5,.6,.8,1.):
        h=z[z.sep<rad]
        w=h[h['shift']==0]
        left=a[~a.gaia.isin(w.row)]
        print('radius',rad,h.groupby('shift').size().to_dict(),'remaining',len(left),'transits',left.gaia.nunique(),flush=True)
        if rad==.6:
            print(left[['gaia','seed','extra','n','r','H','rms','held','seasons']].sort_values('held').head(12).round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    summary()
