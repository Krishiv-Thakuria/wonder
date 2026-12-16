"""Track prior detections grouped with viable 2016 and 2017 positions."""
from decam_juneslits import *
import re

def profile_candidates():
    q=pd.read_csv(p/'slit-test.csv')
    e=pd.read_csv(p/'all_visits.csv').set_index('expnum')
    q['ratio']=q.fwhm/e.loc[q.expnum].fwhm.to_numpy()
    el=pd.DataFrame([elements(a) for a in q[statecols].to_numpy()],index=q.index)
    q['q'],q['inc'],q['H']=el.q,el.inc,22.68-10*np.log10(el.r)
    return q[(q.loss<.255)&(q.q>16)&q.ratio.between(.6,2.4)]

def add():
    z=profile_candidates()
    dest=p/'stationary'
    dest.mkdir(exist_ok=True)
    def known():
        a=[pd.read_csv(f) for f in dest.glob('objects-*.csv.gz')]
        return pd.concat(a,ignore_index=True) if a else pd.DataFrame(columns=['id'])
    d=known()
    ids=sorted(set(z.objectid)-set(d.id))[:100]
    if ids:
        assert all(re.fullmatch('[0-9]+_[0-9]+',k) for k in ids)
        sql='select id,ra,dec,mjd,deltamjd,ndet,nphot,class_star,flags,vrmag,vrerr from nsc_dr2.object where id in ('+','.join("'"+k+"'" for k in ids)+')'
        if (ROOT/'halt').exists():return
        b=nsc(sql,timeout=134)
        if not b.startswith(b'id,ra,dec'):raise ValueError(b[:85])
        write(dest/('objects-'+hashlib.sha256(sql.encode()).hexdigest()[:13]+'.csv.gz'),b)
        d=known()
    a=z.merge(d[['id','deltamjd','ndet','class_star']].rename(columns={'id':'objectid'}),on='objectid')
    a.to_csv(p/'screened.csv',index=False)
    print('candidate observations',len(z),'checked',len(a),'short',sum(a.deltamjd<.42),flush=True)
    u=a[a.deltamjd<.42].sort_values('loss')
    print(u[['objectid','expnum','V','H','loss','q','inc','ratio','ndet']].head(11).round(3).to_string(index=False),flush=True)

def monitor():
    last=0
    end=time.monotonic()+89*60.
    while time.monotonic()<end and not (ROOT/'halt').exists() and not (home/'stop').exists():
        n=len(list(home.glob('*.csv.gz')))
        if n>last:
            print('files',n,flush=True)
            link()
            add()
            last=n
            time.sleep(120)
        else:time.sleep(90)
if __name__=='__main__':monitor()
