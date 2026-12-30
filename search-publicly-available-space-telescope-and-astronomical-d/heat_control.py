"""Get optical and infrared field controls for J025259.75+094411.9."""
from heat_data import *
from xmatch import irsa
from heat_epochs import NCOLS
ZT='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'
STAR='21174364863552000'
RA=43.2490369
DEC=9.7366665


def ztf():
    for name,radius in [('target',.001),('field',.053)]:
        p=fetch(DIR/(name+'-z.csv'),ZT,params={'POS':f'CIRCLE {RA} {DEC} {radius}','FORMAT':'csv'},interval=2)
        print(name,p.stat().st_size,flush=True)


def neighbors():
    q=pd.read_csv(OUT/'experiments.csv')
    target=q[q.xrow==3778]
    fields='designation,ra,dec,w1mpro,w2mpro,ph_qual,cc_flags,ext_flg,nb,w1rchi2,w2rchi2'
    d=irsa(target,'allwise_p3as_psd',fields,780,'heat/nearby')
    d=d[(d.ph_qual.str[:2]=='AA')&(d.cc_flags.str[:2]=='00')&(d.ext_flg==0)&(d.nb==1)&
        (d.w1rchi2<2)&(d.w2rchi2<2)].copy()
    t=d[d.dist_x<1.]
    assert len(t)==1
    d['dm']=np.hypot(d.w1mpro-t.w1mpro.iloc[0],d.w2mpro-t.w2mpro.iloc[0])
    g=pd.concat([t,d[d.dist_x>25].nsmallest(24,'dm')]).reset_index(drop=True)
    g['xra']=g.ra
    g['xdec']=g.dec
    g['xrow']=g.index
    g.to_csv(OUT/'neighbors.csv',index=False)
    print('comparison ensemble',len(g),g.w1mpro.agg(['min','max']),flush=True)
    a=irsa(g,'neowiser_p1bs_psd',NCOLS,2.,'heat/local')
    print(len(a),flush=True)
    return g,a


if __name__=='__main__':
    ztf()
    neighbors()
