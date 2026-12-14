"""Cross-check the refined 18-row linkage back on PS1 with no fitted PS1 positions."""
from follow import orbit
from second import folder
from second_stack import measure
import pandas as pd,numpy as np

def run():
    f=orbit()
    rows=pd.read_csv(folder/'ps1.csv')
    measure(f,rows[rows.badflag==0],folder,'crosscheck',np.linspace(-3,3,241),
            {'g':23.5,'r':22.7,'i':22.4,'z':22.3,'y':22.25})
if __name__=='__main__':run()
