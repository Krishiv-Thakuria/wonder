"""Query SIMBAD IDs by coordinates. Cone associations are for triage only."""
import pandas as pd
from common import C,fetch
from download import sample

SIMBAD="https://simbad.idia.ac.za/simbad/sim-tap/sync"

def nearby(tic,ra,dec):
    q=f"""SELECT TOP 50 b.main_id,b.otype,b.ra,b.dec,b.nbref,
    DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',{ra:.8f},{dec:.8f}))*3600 AS separation
    FROM basic AS b WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),
    CIRCLE('ICRS',{ra:.8f},{dec:.8f},0.04)) ORDER BY separation"""
    p=fetch(C/f'simbad/{tic}.csv',SIMBAD,params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},interval=3)
    t=pd.read_csv(p)
    if 'main_id' not in t: raise ValueError(p.read_text()[:120])
    return t


def identify(tics):
    d=sample().drop_duplicates('tic').set_index('tic')
    for tic in tics:
        row=d.loc[tic]
        tab=nearby(tic,row.RA_ICRS,row.DE_ICRS)
        print(tic,'  '.join(f"{r.main_id} ({r.otype} {r.separation:.1f})" for r in tab.head(6).itertuples()),flush=True)


def papers(tic):
    row=sample().set_index('tic').loc[[tic]].iloc[0]
    sources=nearby(tic,row.RA_ICRS,row.DE_ICRS)
    ids=','.join("'"+x.replace("'","''")+"'" for x in sources.main_id.iloc[:2])
    def query(stage,q):
        p=fetch(C/f'simbad/{tic}_{stage}.csv',SIMBAD,params={'REQUEST':'doQuery','LANG':'ADQL',
                        'FORMAT':'csv','QUERY':q},interval=3)
        return pd.read_csv(p)
    refs=query('bibs',f"""SELECT TOP 200 b.main_id,h.oidbibref FROM basic AS b
    JOIN has_ref AS h ON b.oid=h.oidref WHERE b.main_id IN ({ids})""")
    keys=','.join(str(int(i)) for i in refs.oidbibref.unique())
    if not keys: return refs
    bibs=query('papers',f"""SELECT r.oidbib,r.bibcode,r.title,r.doi FROM ref AS r
    WHERE r.oidbib IN ({keys})""")
    return refs.merge(bibs,left_on='oidbibref',right_on='oidbib')
