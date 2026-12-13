"""Generate a portable study table using the published aggregate results."""
import json
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parent
PAIRS=[('stack','strong'),('field','local'),('field','crw'),('field','hmm'),('field','fixed')]
def payload():
    catalog=pd.read_csv(ROOT/'studies.csv').fillna('').set_index('id')
    records=[]
    for split in ['test','reserve']:
        a=pd.concat([pd.read_csv(ROOT/f'results/{split}_{k}.csv') for k in ['main','double','gap']])
        for study,df in a.groupby('study'):
            t=catalog.loc[study]
            entry=dict(id=study,common=t.common,taxon=t.species,split=split,cluster=t.cluster,
                       group=t.group,credit=t.credit,doi=t.doi,cases={})
            for k,d in df.groupby('scenario'):
                loss=d[[*{m for pair in PAIRS for m in pair}]].mean()
                entry['cases'][k]=dict(n=int(d.n.sum()),tracks=len(d),
                      scores=[[round(float(loss[m]),8),round(float(loss[b]),8)] for m,b in PAIRS])
            records.append(entry)
    return records

if __name__=='__main__':
    data=json.dumps(payload(),ensure_ascii=False,separators=(',',':')).replace('<',r'\u003c')
    doc=(ROOT/'explorer.template.html').read_text().replace('/* STUDY_DATA */',data)
    (ROOT/'study-explorer.html').write_text(doc)
