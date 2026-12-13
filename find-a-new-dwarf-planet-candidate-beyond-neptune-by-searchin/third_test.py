"""Score the 2013–15 fit using strictly earlier PS1 images."""
from second_stack import measure
from third import associated,solve,folder
from ps1_tests import run
import pandas as pd,numpy as np

def evaluate():
    f=solve(associated())
    s=pd.read_csv(folder/'ps1.csv')
    d=s[(s.mjd<56548.)&(s.badflag==0)]
    grid=np.linspace(-3,3,241)
    measure(f,d,folder,'earlier',grid,{'g':24.0,'r':23.2,'i':22.9,'z':22.7,'y':22.65})
    frame=pd.read_csv(folder/'earlier.csv')
    frame['night']=np.floor(frame.mjd).astype(int)
    frame.to_csv(folder/'ps1-measure.csv',index=False)
    (folder/'ps1-scores.npz').write_bytes((folder/'earlier.npz').read_bytes())
    run(folder)
if __name__=='__main__':evaluate()
