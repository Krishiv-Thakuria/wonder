"""Additional group recordings withheld from the initial transfer experiments."""
from arena_fetch import zen
for code,digest in [('B','3a0ed635eb5e33202da2c8aa7dcff65e'),('C','b57b6a11615a9275e65bd782ede2c276')]:
    zen.FILES['shoal'+code]=(17141691,f'Experimental_school_Hamilton_recording_{code}.csv',digest)
if __name__=='__main__':
    zen.DATA.mkdir(exist_ok=True)
    for key in ['shoalB','shoalC']:
        zen.download(key)
