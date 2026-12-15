"""Hold-out cutouts chosen by two competing orbit predictions."""
from decam_predict13 import *
def planned(days):
    u=pd.read_csv(where/'visits.csv')
    x=pd.read_csv(where/'range.txt.gz',sep=r'\s+')
    p=pd.read_csv(pack/'forecasts.csv')
    rows=[]
    for day in days:
        a=u[u.mjd.astype(int)==day]
        f=p[p.mjd.astype(int)==day]
        for (band,proj,sub),b in a.groupby(['filter','projcell','subcell']):
            ra=np.r_[f.shortra,f.longra]
            dec=np.r_[f.shortdec,f.longdec]
            size=round(180+4.1*(np.ptp(ra)*3300+4.6*max(f.shortsig)))
            x0,y0=(ra.max()+ra.min())/2,(dec.max()+dec.min())/2
            archive=x[(x.projcell==proj)&(x.subcell==sub)&(x['filter']==band)&(x.badflag==0)&(abs(x.mjd-day)>115)]
            archive=archive.drop_duplicates('filename').sort_values('mjd')
            if len(archive)>5:archive=archive.iloc[np.linspace(0,len(archive)-1,5).astype(int)]
            print(day,band,sub,len(b),len(archive),size,flush=True)
            for kind,g in [('science',b),('reference',archive)]:
                for r in g.itertuples():
                    rows.append(dict(day=day,kind=kind,band=band,proj=proj,sub=sub,mjd=r.mjd,ra=x0,dec=y0,size=size,
                            filename=r.filename,key=str(day)+'-'+r.shortname))
    return pd.DataFrame(rows)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('days',type=int,nargs='+')
    a=p.parse_args()
    for day in a.days:
        name=f'forecast-{day}.csv'
        if not (where/name).exists():planned([day]).to_csv(where/name,index=False)
        cutouts(day,day,name)
