"""Repeat the archival search with every bound crowded-field quintet below 0.35 arcsec."""
import pandas as pd
from survey_long import process,ROOT,rows,folder


def run():
    raw=rows()
    raw=raw[(raw['mjd']>52000)&(raw['mjd']<61500)]
    table=pd.read_csv(ROOT/'dense-extra.csv')
    w=table[table.bound&(table.rms<.35)]
    folder.mkdir(exist_ok=True)
    for k,g in w.groupby('field'):
        src=ROOT/('dense' if k=='dense' else 'dense28')
        ids=set(' '.join(g.ids).split())
        x=pd.concat([a[a.id.isin(ids)] for a in pd.read_csv(src/'all.csv.gz',chunksize=180000)])
        x=x.drop_duplicates('id').set_index('id')
        for r in g.itertuples():
            key=f'quintet-{k}-{r.band}-{r.seed}'
            if (folder/(key+'.json')).exists():continue
            if (ROOT/'halt').exists():break
            process(key,x.loc[r.ids.split()].reset_index(),raw)


if __name__=='__main__':run()
