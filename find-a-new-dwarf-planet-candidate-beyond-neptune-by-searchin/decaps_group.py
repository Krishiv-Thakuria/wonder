"""Recover sub-day DECaPS2 groups filtered out by the single-visit search."""
from decaps_strip import *
from itertools import combinations
multi=work/'multi'
def query_multi(x,y,r):
    fields=['obj_id','ra','dec','epochmean','epochrange','ndet','ndet_ok']
    for prefix in ['nmag','mean_mag','snr_avg','fracflux_avg']:
        fields.extend([prefix+'_'+k for k in bands])
    sql='select '+','.join(fields)+f' from decaps_dr2.object where q3c_radial_query(ra,dec,{x:.8f},{y:.8f},{r:.7f}) and ndet+0 between 2 and 6 and ndet=ndet_ok and epochrange+0 between .0004 and .24'
    return get(sql)
def candidates(center,a,ex):
    ra,dec,r=center
    dist=AS*norm(vec(ex.ra,ex.dec)-vec(ra,dec))/3600
    e=ex[dist<r+1.28].copy().reset_index(drop=True)
    options={}
    for key,z in a.drop_duplicates(['epochmean','epochrange','ndet']).iterrows():
        v=e[abs(e.mjd-z.epochmean)<z.epochrange+.000005]
        good=[]
        if len(v)>34:continue
        for ii in combinations(v.index,int(z.ndet)):
            idx=np.array(ii)
            t=e.mjd.values[idx]
            if abs(np.ptp(t)-z.epochrange)*86400>.15 or abs(np.mean(t)-z.epochmean)*86400>.15:continue
            y=e.iloc[idx]
            good.append((t.mean()+y.exptime.mean()/172800.,' '.join(y.expnum.astype(str)),''.join(sorted(y['filter']))))
        options[(z.epochmean,z.epochrange,z.ndet)]=good
    return options
def prep(center,a,ex):
    options=candidates(center,a,ex)
    rows=[]
    for z in a.itertuples():
        band=''.join(sorted(''.join(k*int(getattr(z,'nmag_'+k)) for k in bands)))
        match=[e for e in options.get((z.epochmean,z.epochrange,z.ndet),[]) if e[2]==band]
        if len(match)!=1:continue
        t,ids,b=match[0]
        vals=[getattr(z,'mean_mag_'+k)+c for k,c in zip(bands,[-.44,.31,.58,.72,.76]) if k in band]
        sn=[getattr(z,'snr_avg_'+k) for k in set(band)]
        frac=[getattr(z,'fracflux_avg_'+k) for k in set(band)]
        rows.append(dict(id='C'+str(z.obj_id),ra=z.ra,dec=z.dec,mjd=t,expnum=ids,band=b,V=np.median(vals),
                         span=np.ptp(vals),snr=max(sn),frac=min(frac),minutes=z.epochrange*1440,n=z.ndet))
    return pd.DataFrame(rows)
def run(start,stop):
    multi.mkdir(parents=True,exist_ok=True)
    ex=all_visits()
    fails=0
    for i,c in enumerate(centers()):
        if not start<=i<stop:continue
        p=multi/f'{i:03d}.csv.gz'
        if p.exists():continue
        if any((w/'stop').exists() for w in (strip,multi,work)) or (ROOT/'halt').exists():return
        print('query',i,c,flush=True)
        try:
            a=query_multi(*c)
            b=prep(c,a,ex)
            print('multi',i,len(a),len(b),flush=True)
            if len(b):
                print(b.band.value_counts().head().to_dict(),b[['V','span','snr','frac','minutes']].median().round(3).to_dict(),flush=True)
                b.to_csv(p,index=False)
            fails=0
        except (ValueError,RequestException) as err:
            res=getattr(err,'response',None)
            print('issue',i,str(err)[:120],res.content[:120] if res is not None else '',flush=True)
            fails+=1
            if fails>=2 or getattr(res,'status_code',0) in [401,403,429]:return
        if i+1<stop:time.sleep(73+fails*75)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=1)
    a=p.parse_args()
    run(a.start,a.stop)
