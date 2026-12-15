"""Test four-season field fits for individual coincidences with foreground objects."""
from four_years import *
from season_identify import lookup
outer=base/'outer-2400-83'
def rows():
    for tile in [5,2,0,1,3,4]:
        folder=outer/f'{tile:03d}'
        if not (folder/'positions.csv').exists():continue
        d=pd.read_csv(folder/'positions.csv')
        for row in d.itertuples():yield tile,row
def check():
    w=outer/'skybot'
    w.mkdir(exist_ok=True)
    err=0
    for i,row in rows():
        if (ROOT/'halt').exists() or (base/'stop').exists() or (w/'stop').exists():return
        cached=(w/(row.id+'.txt')).exists()
        try:
            a=lookup(row,w)
            hits=[line for line in a.splitlines() if '|' in line and not line.startswith('#')]
            print(i,row.id,len(hits),[text[:148] for text in hits[:2]],flush=True)
            err=0
        except Exception as e:
            err+=1
            print(type(e).__name__,str(e)[:112],flush=True)
            if err>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        if not cached:time.sleep(26+42*err)
if __name__=='__main__':check()
