"""Use a position- and quality-limited AllWISE color cut, then audit blends."""
from xmatch import positions,irsa,twomass,gaia
import pandas as pd
import numpy as np
from common import O,C


def select():
    d=positions()
    w=irsa(d)
    q=d.merge(w,left_on='xrow',right_on='xrow_01')
    q=q.sort_values('dist_x').drop_duplicates('xrow')
    q=q[(q.dist_x<.8)&(q.ph_qual.str[:2]=='AA')&(q.cc_flags=='0000')&(q.ext_flg==0)&(q.nb==1)].copy()
    q['color']=q.w1mpro-q.w2mpro
    q['color_err']=np.hypot(q.w1sigmpro,q.w2sigmpro)
    q['GW']=q.Gmag-q.w1mpro
    print(len(d),'Gaia sources',w.xrow_01.nunique(),'AllWISE associations within 6 arcsec',len(q),'after cuts')
    return q.sort_values('color',ascending=False).reset_index(drop=True)


def blends(q):
    g=gaia()
    j=twomass()
    data=[]
    for r in q.itertuples():
        rows=g[(g.xrow_01==r.xrow)&(g.source_id!=r.GaiaEDR3)]
        # Project the other Gaia stars to the approximate 2010.5 AllWISE epoch.
        dx=(rows.ra-r.xra)*np.cos(np.deg2rad(r.xdec))*3600-5.5*rows.pmra.fillna(0)/1000
        dy=(rows.dec-r.xdec)*3600-5.5*rows.pmdec.fillna(0)/1000
        rad=np.hypot(dx,dy)
        m=j[j.xrow_01==r.xrow].sort_values('dist_x')
        match=m[m.dist_x<1.]
        if len(match):
            cat=match.iloc[0]
            info={'J':cat.j_m,'K':cat.k_m,'quality':cat.ph_qual}
        else: info={}
        data.append(dict(neighbor_arcsec=rad.min(),neighbor_G=rows[rad<6].phot_g_mean_mag.min(),
                         nearby_2mass=((m.dist_x>=1)&(m.dist_x<8)).sum(),**info))
    return pd.concat([q,pd.DataFrame(data)],axis=1)


def references(cases):
    fields='designation,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1snr,w2snr,ph_qual,cc_flags,ext_flg,nb,w1rchi2,w2rchi2'
    f=irsa(cases,'allwise_p3as_psd',fields,480,'comparison')
    print('field sources',len(f))
    f=f[(f.dist_x>20)&(f.nb==1)&(f.ext_flg==0)&(f.cc_flags=='0000')&
        (f.ph_qual.str[0].isin(['A','B']))&(f.ph_qual.str[1].isin(['A','B','C']))&
        (f.w1rchi2<1.5)&(f.w2rchi2<1.5)]
    rows=[]
    for i,c in cases.iterrows():
        field=f[f.xrow_01==c.xrow]
        # Retain the nearest comparison sources in
        # two-band magnitude space to control common sensitivity drifts.
        delta=(field.w1mpro-c.w1mpro)**2+(field.w2mpro-c.w2mpro)**2
        refs=field.loc[delta.nsmallest(25).index]
        print(c.WDJname,len(refs),np.median(refs.w1mpro),np.median(refs.w2mpro))
        for _,r in pd.concat([cases.loc[[i]],refs]).iterrows():
            rows.append(dict(xrow=len(rows),xra=r.ra,xdec=r.dec,tic=c.tic,
                      source=r.designation,primary=r.designation==c.designation,
                      W1=r.w1mpro,W2=r.w2mpro))
    return pd.DataFrame(rows)


def neo(d):
    fields='ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,ph_qual,cc_flags,saa_sep,moon_masked'
    # Limit each request to one field and its comparison set.
    result=[]
    for i,(tic,group) in enumerate(d.groupby('tic')):
        print('retrieving NEOWISE field',tic,flush=True)
        a=irsa(group,'neowiser_p1bs_psd',fields,2.5,'epochs-'+str(tic))
        print(len(a),flush=True)
        result.append(a)
    return pd.concat(result,ignore_index=True)


if __name__=='__main__':
    q=blends(select())
    print(q.head(10)[['WDJname','color','neighbor_arcsec','neighbor_G','nearby_2mass','J','K','quality']].round(2).to_string(index=False))
    q.to_csv(O/'matches.csv',index=False)
    cases=q[q.color>.5]
    refs=references(cases)
    refs.to_csv(O/'refs.csv',index=False)
    ne=neo(refs)
    ne.to_csv(O/'neo.csv',index=False)
