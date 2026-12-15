"""Repeat the four-night fits, then compare their directions with all same-night visits."""
from rubin_drift import *
from shutil import copyfile

def replay(live):
    p=pd.DataFrame(run(freeze=live)).sort_values(['nights','n','rms'],ascending=[False,False,True]).reset_index(drop=True)
    h,d=load(False,False)
    if live:copyfile(area/'adjacent.csv',saved/'dec-adjacent.csv')
    raw=pd.read_csv(saved/'dec-adjacent.csv')
    m=dataset()
    q=raw[abs(raw.utc-d.utc.iloc[145])<.2]
    q=centered(d.iloc[145],q)
    q=q[(q.distance<abs(q.hours)*85+.55)&(q.distance<29)&(abs(q.V-d.V.iloc[145])<1.35)].sort_values('utc')
    print('February trail',len(q),'visits',q.visit.nunique(),'speed rms hours distance',assess(q))
    print('December trail',len(m)-1,'speed rms hours distance',assess(m.iloc[:-1]))
    assert len(q)==12 and assess(q)[0]>38 and assess(q)[1]<.11
    n=0
    for j,r in p.iterrows():
        e=d.iloc[[int(k) for k in r.src.split()]]
        a=pd.concat([e,m],ignore_index=True).sort_values('utc')
        g=solve(to_obs(a),r[cols].values.astype(float),r.epoch)
        assert abs(g.rms-r.rms)<.001
        if e.measurement_id.isin(q.measurement_id).any():
            xy=g.predict(q.utc.values,'X05')[0]
            expected=assess(q.assign(ra=xy[:,0],dec=xy[:,1]))[0]
            end=AS*norm(vec(*xy[-1])-vec(q.ra.iloc[-1],q.dec.iloc[-1]))
            print('case',j,'r',round(r.r,3),'predicted speed',round(expected,3),'end miss',round(end,2))
            assert expected<3 and end>20
            n+=1
    assert n==sum(p.H<5.8)==4
    print('Minimum H proxy among other hypotheses',p[p.H>=5.8].H.min())

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    replay(parser.parse_args().freeze)
