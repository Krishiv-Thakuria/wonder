"""Verify short-arc identifications against real astrometry, omitting marginal extensions."""
from decam_angularseasons import freeze,verify,Path,pd,argparse
archive=Path('measurements')/'angular-matches'
targets=[(1016,0,'2026-EW145'),(1009,0,'2026-EL146'),(1024,0,'2026-GR22'),(1017,0,'2015-HN198')]
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze(archive,targets)
    ex=pd.read_csv(archive/'visits.csv')
    for i,k,name in targets:verify(archive/name,k,ex,.40)
