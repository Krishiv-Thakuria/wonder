"""Are the candidate Sloan detections also present in later NOIRLab observations?"""
from movers_repeat import *
from pathlib import Path

saved=Path('measurements')


def freeze():
    w=folder/'blind'
    x=pd.read_csv(w/'itf-tested.csv')
    x=x[x.ok].copy()
    d=pd.read_csv(w/'itf-packets.csv',dtype={'code':str})
    v=pd.read_csv(w/'persistent.csv')
    x.to_csv(saved/'movers-tested.csv',index=False)
    d.to_csv(saved/'movers-observed.csv',index=False)
    v.to_csv(saved/'movers-repeat.csv',index=False)
    sample().to_csv(saved/'movers-sample.csv',index=False)


def report():
    x=pd.read_csv(saved/'movers-tested.csv')
    d=pd.read_csv(saved/'movers-observed.csv',dtype={'code':str})
    v=pd.read_csv(saved/'movers-repeat.csv')
    a=pd.read_csv(saved/'movers-sample.csv')
    assert len(a)==a.id.nunique()==500
    assert v.sloan.isin(a.id).all() and (v.deltamjd>90).all() and (v.ndet>=3).all()
    print('positions checked',len(a),'solutions',len(x))
    z=d[d.code=='645'].copy()
    # At each point keep only the nearest qualifying source. Test five
    # radii and show the displaced controls under the same selection.
    for radius in [.35,.50,.6,.8,1.]:
        h=v[v.sep<radius]
        fixed=h[h.shiftdec==0]
        assert fixed.sloan.is_unique
        print('radius',radius,h.groupby('shiftdec').sloan.nunique().to_dict())
        z['fixed']=z.id.isin(fixed.sloan)
        by=z.groupby(['seed','extra']).fixed.sum().rename('repeated')
        t=x.merge(by,on=['seed','extra'],validate='one_to_one')
        assert len(t)==len(x)
        t=t[t.seasons>=3]
        print('three seasons',len(t),t.repeated.value_counts().to_dict(),'bright',t[t.H<5.65].repeated.value_counts().to_dict())
        if radius==.6:
            print('within .6',fixed.deltamjd.median(),fixed.sep.median(),fixed.ndet.median())
            print('priority',t[(t.repeated<2)&(t.H<5.65)].sort_values('rms')[['seed','H','r','q','station','n','inc','rms','held','repeated']].head(15).round(3).to_string(index=False))
            more=d[d.code!='645'].merge(t[['seed','extra','repeated']],on=['seed','extra'])
            for k,s in more.groupby('code'):
                groups=s.sort_values('mjd').groupby(['seed','extra'])
                a,b=groups.first(),groups.last()
                dt=(b.mjd-a.mjd)*86400.
                u=norm(vec(a.ra,a.dec)-vec(b.ra,b.dec))*AS
                print(k,len(dt),'median seconds, separation, rate per hour',np.round([dt.median(),np.median(u),np.median(u*3600/dt)],3),
                      'repeats',a.repeated.value_counts().to_dict())
            yield t


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    list(report())
