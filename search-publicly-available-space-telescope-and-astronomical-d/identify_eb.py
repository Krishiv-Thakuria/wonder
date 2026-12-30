"""Batch VizieR cone checks on two candidate eclipse centers."""
from common import C,session
from cutouts import POS
import time

def try_query(tic,cat,rad=35):
    ra,dec=POS[tic]
    path=C/('ident-'+str(tic)+'-'+cat.replace('/','-')+'.txt')
    if not path.exists():
        q={'-source':cat,'-out.max':60,'-c':f'{ra} {dec:+.7f}','-c.rs':rad,'-out.add':'_r','-sort':'_r'}
        for host in ['vizier.idia.ac.za','vizier.cfa.harvard.edu']:
            try:
                time.sleep(3)
                r=session.get('https://'+host+'/viz-bin/asu-tsv',params=q,timeout=(8,30))
                r.raise_for_status()
                if 'QUERY_STATUS=ERROR' not in r.text and '#Title:' in r.text and 'Error=' not in r.text:
                    path.write_bytes(r.content)
                    break
            except Exception as e:print(str(e)[:100],flush=True)
    if not path.exists():
        raise RuntimeError(f'No valid catalog response for {tic} in {cat}')
    if path.exists():
        print(tic,cat,flush=True)
        print('\n'.join(x[:200] for x in path.read_text().splitlines() if x and not x.startswith('#'))[:1100],flush=True)

if __name__=='__main__':
    for cat in ['IV/39/tic82','B/vsx/vsx']:
        for tic in POS: try_query(tic,cat)
