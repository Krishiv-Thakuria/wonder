"""Continue sparse-field testing and verify an 89 au trial against further exposures."""
import decam_sparseproof as s
from decam_sparsereview import review
import argparse,shutil
s.archive=s.Path('measurements')/'chromatic-next'
fields=[11,13,14,15,16,17,18,20,23,24,25,27,29,30,32,33,36,38,39]
def check(freeze=False,full=False):
    name='independent-0'
    if freeze:
        s.freeze(fields)
        shutil.copytree(s.folder/'015'/name,s.archive/'015'/name,dirs_exist_ok=True)
    if full:s.replay()
    s.stats()
    review(s.archive/'015',0,s.pd.read_csv(s.archive/'visits.csv.gz'))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--full',action='store_true')
    a=p.parse_args()
    check(a.freeze,a.full)
