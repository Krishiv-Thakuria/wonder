"""Combine PS1 exposure fits, TESS measurements and injection tests for two paths."""
from pan_tess import *
from pan_review import review
import shutil


def freeze(k):
    tag=f'pan-89-{k}-'
    for x in ['means','detections','stack','state','timestamps']:
        name=tag+x+'.csv'
        shutil.copyfile(out/'089'/name,saved/name)
    for x in ['test','scan','single']:
        name=f'ps1-{k}-{x}.csv'
        if x=='single':
            a=pd.read_csv(base/name)
            assert len(a)==len(a[['dx','dy','flux']].drop_duplicates())==36
        shutil.copyfile(base/name,saved/('tess-'+name))


def report(k,fit=True):
    pre=f'pan-89-{k}-'
    if fit:
        r=review(89,k,out,False)
        assert not r['missing'] and not r['same_image']
    s=pd.read_csv(saved/(pre+'stack.csv'))
    a=pd.read_csv(saved/(pre+'state.csv')).iloc[0]
    print('orbit',k,a[['seasons','span','rms','r','H']].to_dict(),'nearest stack',s.groupby('anchor').sep.min().round(3).tolist())
    results,scan,z=[pd.read_csv(saved/f'tess-ps1-{k}-{key}.csv') for key in ['test','scan','single']]
    assert len(results)==5 and len(z)==36
    print(results[['x','y','n','total','sig','flux','controls','exceed']].round(3).to_string(index=False))
    print('positive fifths',(results.filter(regex='^seg').iloc[0]>0).sum())
    print(scan[scan['rank']==0][['direction','score','tested']].round(3).to_string(index=False))
    z['detected']=(z.score>7)&(z.positive>=4)
    print(z.groupby('flux').agg(n=('score','size'),above=('detected','sum'),median=('score','median')).round(3).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--skip-fit',action='store_true')
    a=p.parse_args()
    for k in sector:
        if a.freeze:freeze(k)
        report(k,not a.skip_fit)
