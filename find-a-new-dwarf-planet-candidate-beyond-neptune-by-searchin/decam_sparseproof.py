"""Archive and replay fields from SkyMapper and from the direct NSC service."""
from decam_colordense import *
from decam_colormore import verify
from decam_colortest import run as refit
import tempfile,shutil
from pathlib import Path
archive=Path('measurements')/'chromatic-sparse'
def freeze(fields):
    archive.mkdir(exist_ok=True)
    d=plan().loc[fields]
    d.to_csv(archive/'plan.csv',index_label='field')
    ex=all_visits()
    used=set()
    for i,r in d.iterrows():
        w=(work if i in (9,10) else folder)/f'{i:03d}'
        p=archive/w.name
        p.mkdir(exist_ok=True)
        shutil.copyfile(file(adql(r)) if i in (9,10) else w/'raw.csv.gz',p/'raw.csv.gz')
        for key in ['four.json','stats.json','four.csv','measure.csv.gz','tests.csv','motions.csv','hits.csv']:
            if (w/key).exists():shutil.copyfile(w/key,p/key)
        if (w/'follow'/'tests.csv').exists():
            (p/'follow').mkdir(exist_ok=True)
            for key in ['four.csv','measure.csv.gz','tests.csv','motions.csv']:
                shutil.copyfile(w/'follow'/key,p/'follow'/key)
        used.update(ex.index[norm(vec(ex.ra,ex.dec)-vec(r.ra,r.dec))*AS<3.36*3600])
    ex.loc[sorted(used)].to_csv(archive/'visits.csv.gz',index=False)
def replay():
    d=pd.read_csv(archive/'plan.csv').set_index('field')
    ex=pd.read_csv(archive/'visits.csv.gz')
    with tempfile.TemporaryDirectory() as directory:
        out=Path(directory)
        libs=(pa.library(out),build(out))
        four=[(34,near(out)),(54,years.build(out))]
        for i,r in d.iterrows():
            p=archive/f'{i:03d}'
            w=out/p.name
            w.mkdir()
            shutil.copyfile(p/'raw.csv.gz',w/'raw.csv.gz')
            if i in (15,22,31,34,35,37):
                process_dense(i,ex,out,r)
            else:
                process(i,ex,libs,source=(r,pd.read_csv(p/'raw.csv.gz')),dest=out)
                direct(pd.read_csv(w/'positions.csv.gz'),i,four,region=r,dest=out)
            for key in ['stats.json','four.json']:
                assert json.loads((w/key).read_text())==json.loads((p/key).read_text())
            verify(i,p,w,ex,True)
            if (p/'four.csv').exists():
                assert list(pd.read_csv(w/'four.csv').ids)==list(pd.read_csv(p/'four.csv').ids)
                shutil.copyfile(p/'measure.csv.gz',w/'measure.csv.gz')
                q,m=refit(w,ex)
                c=['p','H','rms','worst','omitted']
                np.testing.assert_allclose(q[c],pd.read_csv(p/'tests.csv')[c],rtol=.001,atol=.001)
def stats():
    d=pd.read_csv(archive/'plan.csv').set_index('field')
    tables=[]
    obs=[]
    rows=[]
    for i in d.index:
        p=archive/f'{i:03d}'
        t=json.loads((p/'stats.json').read_text())
        n=json.loads((p/'four.json').read_text())
        rows.append([i,t['raw'],t['timed'],t['selected'],t['refined'],t['hits'][0],n['paths']])
        for w in [p,p/'follow']:
            if not (w/'tests.csv').exists():continue
            a=pd.read_csv(w/'tests.csv')
            a['key']=pd.read_csv(w/'four.csv').ids.map(lambda y:' '.join(sorted(y.split())))
            tables.append(a.assign(field=i))
            obs.append(pd.read_csv(w/'measure.csv.gz'))
    print('field raw timed selected refined centered four',np.array(rows),np.sum(rows,axis=0))
    z=pd.concat(tables).sort_values('H').drop_duplicates('key')
    print('sets',len(z),'measurements',pd.concat(obs).measid.nunique(),'min omission',z.omitted.min())
    print(z[z.p>.01][['field','trial','n','H','p','r','q','reverse','omitted']].round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',nargs='+',type=int)
    p.add_argument('--stats',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze(a.freeze)
    if not a.stats:replay()
    stats()
