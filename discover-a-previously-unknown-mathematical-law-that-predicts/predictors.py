"""Interpretable directional mean models. All fitted coefficients are real."""
import numpy as np
from design import LAGS, weights, matrix_fit, clip, dot, unit

def local(d):
    u,c,b,z,m=[d[v].to_numpy() for v in ('u','c','b','z','crw')]
    turn=(c+b)/2
    return dict(forward=u, persistence=m*u, speed=z*u, straight=turn*u,
                persistence_turn=m*turn*u, persistence_speed=m*z*u)

def bearings(d):
    return d[[f'r{j}' for j in range(1,9)]].to_numpy()

def kernel(d,exponent=.5,radius=1.,lag_power=0.,start=0):
    r=bearings(d)[:,start:]
    scale=d.scale.values
    lags=LAGS[start:]
    q=abs(r)/(scale[:,None]*radius*lags**exponent)
    return np.average(unit(r)/(1+q),axis=1,weights=lags**lag_power)

def day(d,j,days=7):
    return np.mean([unit(d[f'd{k}_{j}'].values) for k in range(1,days+1)],axis=0)

def clocks(d):
    return {'short':day(d,1)-day(d,0), 'wide':day(d,2)-day(d,-1)}

def variables(d,include_clock=True):
    m=d.crw.to_numpy()
    g=(1-m)**2
    r=bearings(d)
    f=kernel(d)
    out=local(d)
    out.update(return_field=g*f,ungated=f,linear_gate=m*f,
               unscaled=g*unit(r).mean(axis=1),fixed=g*kernel(d,0.,radius=4.),
               ballistic=g*kernel(d,1.,radius=.25),older=g*kernel(d,start=2),
               recent=g*kernel(d,lag_power=-1),remote=g*kernel(d,lag_power=1),
               center=unit(d.home.values),hmm=d.hmm.to_numpy())
    for k in (8,32,128):
        z=d[f'home{k}'].to_numpy()
        out['center'+str(k)]=unit(z)
        out['bounded'+str(k)]=g*unit(z)/(1+abs(z)/(d.scale.to_numpy()*np.sqrt(k)))
    if include_clock:
        out.update(clocks(d))
    return out

BASE=['forward','persistence','speed','straight','persistence_turn','persistence_speed']
CENTERS=['center','center8','center32','center128','bounded8','bounded32','bounded128']
FIELD=['return_field']
CLOCK=['short','wide']
SPEC={
    'speed':BASE[:3],
    'local':BASE,
    'home':BASE+['center'],
    'centers':BASE+CENTERS,
    'strong':BASE+CENTERS+['hmm'],
    'field':BASE+FIELD,
    'stack':BASE+CENTERS+['hmm']+FIELD,
    'plain':BASE+['unscaled'],
    'ungated':BASE+['ungated'],
    'linear':BASE+['ungated','linear_gate'],
    'fixed':BASE+['fixed'],
    'ballistic':BASE+['ballistic'],
    'older':BASE+['older'],
    'recent':BASE+['recent'],
    'remote':BASE+['remote'],
    'diel':BASE+FIELD+CLOCK,
    'all':BASE+CENTERS+['hmm']+FIELD+CLOCK,
}

def fit(d):
    x=variables(d)
    w=weights(d)
    return {model:dict(zip(names,matrix_fit(np.column_stack([x[k] for k in names]),d.y.values,w).tolist()))
            for model,names in SPEC.items()}

def predict(d,models,clock=True,gap=0):
    x=variables(d,clock)
    out={'isotropic':np.zeros(len(d),complex),'crw':d.u.values*d.crw.values**(gap+1),'hmm':x['hmm']}
    for name,beta in models.items():
        if set(beta)<=set(x):
            out[name]=clip(sum(c*x[k] for k,c in beta.items()))
    return out
