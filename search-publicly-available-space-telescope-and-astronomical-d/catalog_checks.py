"""Additional published EB catalog checks at both candidates' positions."""
from identify_eb import try_query,POS
from ebcheck import check
from common import C,session
import time


def scan_catalogs():
    for tic in [44691315,22868360,872529354,22868366,48184317]:
        check(tic)
    for cat in ['IV/39/tic82','B/vsx/vsx','J/ApJS/279/50','J/AJ/170/356']:
        for tic in POS: try_query(tic,cat,35)
    for key,(ra,dec) in POS.items():
        query=f"""SELECT tid,toi,ra,dec,pl_orbper FROM toi WHERE
        ra BETWEEN {ra-.015} AND {ra+.015} AND dec BETWEEN {dec-.012} AND {dec+.012}"""
        path=C/f'toi-{key}.csv'
        if not path.exists():
            time.sleep(3)
            r=session.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',
                          params={'query':query,'format':'csv'},timeout=(10,45))
            r.raise_for_status()
            path.write_bytes(r.content)
        print(key,path.read_text()[:350],flush=True)


if __name__=='__main__':scan_catalogs()
