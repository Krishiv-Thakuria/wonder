"""Process the crowded X05 regions separately, with explicit brightness caps."""
from exchange import build,run,folder,ROOT

if __name__=='__main__':
    lib=build()
    for i,limit,cap in [(10,23.25,30000),(58,23.25,220000),(24,22.50,15000),(1,21.25,7200)]:
        if (ROOT/'halt').exists() or (folder/'stop').exists():break
        try:run(i,lib,limit=limit,cap=cap)
        except RuntimeError as e:print('fail',i,str(e)[:130],flush=True)
