"""Fit global coefficients on development studies only."""
import json
import numpy as np
import pandas as pd
from pathlib import Path
from design import build,weights
from predictors import fit,predict

def run(partial=False):
    d=build('dev',partial=partial,extra=True,hmm=True)
    w=weights(d)
    print('origins',len(d),'clusters',d.cluster.nunique(),flush=True)
    models=fit(d)
    preds=predict(d,models)
    for k,v in preds.items():
        print(f'{k:12} {sum(abs(d.y.values-v)**2*w):.6f}', ' '.join(f'{b:.3f}' for b in models.get(k,{}).values()),flush=True)
    if not partial:
        Path('coefficients.json').write_text(json.dumps(models,indent=2)+'\n')

if __name__=='__main__':
    import sys
    run('--partial' in sys.argv)
