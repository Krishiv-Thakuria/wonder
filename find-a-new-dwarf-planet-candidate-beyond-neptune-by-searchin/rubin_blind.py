"""Freeze a stage-by-stage census and replay cross-ID trail measurements."""
from rubin_trails import *
out=Path('measurements')


def freeze(start,end,tag):
    info=[]
    data=[]
    links=[]
    ts=[]
    for i in range(start,end):
        w=stream/f'{i:03d}'
        rec=json.loads((w/'sample.json').read_text())
        rec.update(json.loads((w/'consensus.json').read_text()))
        rec.update(zip(['pairs','possible','triples'],json.loads((w/'tested.json').read_text())))
        info.append(rec)
        if not rec['qualified']:continue
        d=raw(i)
        t=pd.read_csv(w/'audit.csv')
        assert len(t)==rec['qualified']
        trail=pd.read_csv(w/'trails.csv') if (w/'trails.csv').exists() else pd.DataFrame(columns=['case','trail'])
        rec['fast']=int(sum(t.fast>0))
        rec['repeat_only']=int(sum((t.fast==0)&(t.fixed>0)))
        rec['near']=int(sum(t.sep<10))
        used=set(' '.join(t.ids).split())
        for r in trail.itertuples():
            target=t.iloc[r.case]
            shared=set(target.ids.split())&set(r.trail.split())
            if r.ntrail<8 or len(shared)<2:continue
            used.update(r.trail.split())
            links.append(dict(tile=i,case=r.case,day=r.day,ids=r.trail,shared=len(shared)))
        ts.append(t)
        data.append(d[d.measurement_id.astype(str).isin(used)])
    df=pd.DataFrame(info)
    df.to_csv(out/(tag+'-fields.csv'),index=False)
    pd.concat(ts,ignore_index=True).to_csv(out/(tag+'-paths.csv'),index=False)
    pd.DataFrame(links,columns=['tile','case','day','ids','shared']).to_csv(out/(tag+'-trails.csv'),index=False)
    pd.concat(data,ignore_index=True).drop_duplicates('measurement_id').to_csv(out/(tag+'-obs.csv'),index=False)


def read(tag):
    fields,paths,trails,obs=[pd.read_csv(out/(tag+'-'+k+'.csv')) for k in ('fields','paths','trails','obs')]
    print('field sums including overlap',fields[['received','kept','pairs','possible','triples','supported','qualified','fast','repeat_only','near']].sum().to_dict())
    obs=obs.set_index('measurement_id',drop=False)
    return fields,paths,trails,obs


def replay(tag):
    f,t,l,d=read(tag)
    short=t[(t.fast==0)&(t.fixed==0)&(t.sep>=10)].copy()
    removed=set()
    for r in l.itertuples():
        y=d.loc[list(map(int,r.ids.split()))]
        assert y.visit.nunique()==len(y)
        speed,dist,rms=slopes(y)
        assert speed>8. and dist>2. and rms<.23 and r.shared>=2 and len(y)>=8
        print('fast',r.tile,r.case,r.day,'shared',r.shared,'trail',len(y),'associations',y.oid.nunique(),
            'speed',round(speed,3),'RMS',round(rms,3))
        removed.add((r.tile,r.case))
    print('removed on extended trails',len(removed))
    known=t[(t.sep<10)&(t.fast==0)&(t.fixed==0)]
    print('clean catalog neighbors',known.groupby('near').agg({'n':'max','sep':'max'}).round(3).to_dict())
    print('unique catalog measurements',len(set(' '.join(known.ids).split())))
    earlier=set(pd.read_csv(out/'daily-1034.csv').measurement_id)
    for r in short.itertuples():
        if (r.tile,r.case) in removed:continue
        g=d.loc[list(map(int,r.ids.split()))]
        common=earlier&set(g.measurement_id)
        print('surviving',r.tile,r.case,r.n,'ab1034',len(common),'RMS',round(r.rms,3),'r',round(r.r,3),'H',round(r.H,3))
        if common:assert set(g.measurement_id)==earlier
    if tag=='virgo':
        for i,j in [(2,1),(0,1)]:
            p=t[(t.tile==i)&(t.case==j)].iloc[0]
            u=d.loc[list(map(int,p.ids.split()))]
            z=solve(u.reset_index(drop=True),[tuple(range(len(u)))])
            assert len(z)==1 and abs(z.iloc[0].rms-p.rms)<.002
            print('independent grid replay',i,j,z[['n','lo','r','hi','H','rms']].round(4).to_dict('records'))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',nargs='?',default='virgo')
    p.add_argument('--freeze',nargs=2,type=int)
    a=p.parse_args()
    if a.freeze:freeze(*a.freeze,a.tag)
    replay(a.tag)
