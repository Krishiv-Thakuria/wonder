"""Check all nearby detections on independent nights for long-lived catalog sources."""
from decam_colorextra import *
def review(folder,live=False):
    p=pd.read_csv(folder/'plan.csv')
    batches=sorted(folder.glob('meas-*.csv.gz'))
    d=pd.concat([pd.read_csv(f) for f in batches],ignore_index=True)
    b=check(d,p)
    assert b.measid.nunique()==len(d)
    names=list(b.objectid)
    assert all(re.fullmatch('[0-9]+_[0-9]+',u) for u in names)
    out=folder/'durations.csv.gz'
    if live and not out.exists():
        sql=('select id,ra,dec,mjd,ndet,deltamjd,gmag,rmag,imag,zmag,asemi,bsemi,class_star from nsc_dr2.object where id in ('+
             ','.join("'"+u+"'" for u in names)+')')
        raw=nsc(sql,timeout=150)
        if not raw.startswith(b'id,ra,dec'):raise ValueError(raw[:90])
        write(out,raw)
    u=pd.read_csv(out)
    a=b.merge(u[['id','ndet','deltamjd','rmag']],left_on='objectid',right_on='id')
    assert len(a)==len(b)
    print(len(p),'dates',len(a),'matches',sum(a.deltamjd>10),'persistent',flush=True)
    print(a[['objectid','expnum','filter','V','magerr_auto','ndet','deltamjd','miss','scaled']].round(4).to_string(index=False))
    return a
if __name__=='__main__':
    review(work/'004'/'extra-5',True)
