"""Find other nights within 17 days of a coherent multicolor motion."""
from decam_colorstrong import *
def cone_sql(r,days):
    radius=.007+days*24*6.9/3600
    return ('select id,ra,dec,mjd,raerr,decerr,ndet,deltamjd,nphot,gmag,rmag,imag,zmag,vrmag,gerr,rerr,ierr,zerr,vrerr,'
        'flags,fwhm,asemi,bsemi,class_star from nsc_dr2.object where '
        f'q3c_radial_query(ra,dec,{r.ra:.8f},{r.dec:.8f},{radius:.6f}) and mjd between {r.mjd-days:.5f} and {r.mjd+days:.5f} '
        f'and deltamjd<0.4 and nphot>=1 and flags<=7 and bsemi>.39*asemi and fwhm between .4 and 3.2 '
        f'and least(gmag,rmag,imag,zmag,vrmag) between {r.V-2.2:.4f} and {r.V+1.75:.4f} '
        'and least(gerr,rerr,ierr,zerr,vrerr) between .0001 and .27 '
        f'and abs(dec-({r.dec:.8f})) < .002+.0465*abs(mjd-{r.mjd:.7f}) '
        f'and abs(ra-({r.ra:.8f})) < .002+.0475*abs(mjd-{r.mjd:.7f}) limit 55000')
def fetch(limit,days):
    y=pd.read_csv(work/'strong.csv')
    folder=work/'arc'
    folder.mkdir(exist_ok=True)
    for r in y.head(limit).itertuples():
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        p=folder/f'{r.id}-{days}.csv.gz'
        if p.exists():continue
        print('ask',r.id,days,r.ndet,flush=True)
        b=nsc(cone_sql(r,days),timeout=212)
        if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=55000:raise ValueError((b[:120],b.count(b'\n')))
        write(p,b)
        a=pd.read_csv(p)
        print(len(a),a.mjd.astype(int).nunique(),'dates',r.id in set(a.id),flush=True)
        time.sleep(88)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--days',type=int,default=17)
    p.add_argument('--limit',type=int,default=12)
    a=p.parse_args()
    fetch(a.limit,a.days)
