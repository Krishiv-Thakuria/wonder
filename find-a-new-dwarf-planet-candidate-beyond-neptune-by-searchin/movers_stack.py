"""Check each position in an apparent Sloan orbit on separate stacked images."""
from movers_confirm import *
from stripe_deep import analyze


def run(tag):
    w=folder/'blind'
    d=pd.read_csv(w/(tag+'-packets.csv'),dtype={'code':str})
    s=pd.read_csv(w/(tag+'-tested.csv'))
    z=d[d.seed.isin(s[s.ok&(s.seasons>=3)&(s.H<6.2)].seed)]
    d=z[z.code=='645'].drop_duplicates('id')
    if len(d)>80:raise ValueError('review targets first')
    results=[]
    for r in d.itertuples():
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        try:
            t=analyze(r)
            if len(t):
                print(r.seed,r.id,'sn',t.sn.round(1).tolist(),'sep',t.sep.round(2).tolist(),flush=True)
                results.append(t.assign(seed=r.seed))
                pd.concat(results,ignore_index=True).to_csv(w/(tag+'-dr10.csv'),index=False)
        except Exception as e:
            print('error',str(e)[:130],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(13)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['local','itf'])
    run(p.parse_args().tag)
