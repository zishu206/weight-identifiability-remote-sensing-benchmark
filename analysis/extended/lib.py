# -*- coding: utf-8 -*-
"""Estimand and multistart utilities; original outputs remain unchanged."""
from pathlib import Path
import sys
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
BASELINE = Path(__file__).resolve().parents[1] / 'baseline'
sys.path.insert(0, str(BASELINE))
from experiment_lib import _fit_constrained, positive_normalize


def ridge_warm_start(X,y,alpha=1.0):
    scaler=StandardScaler().fit(X)
    model=Ridge(alpha=alpha).fit(scaler.transform(X),y)
    raw=model.coef_/scaler.scale_
    w=np.clip(raw,0,None)
    if not np.isfinite(w).all() or w.sum()<=0:
        w=np.full(X.shape[1],1/X.shape[1])
    else:
        w=w/w.sum()
    return w,raw


def fit_constrained_multistart(X,y,mechanism,seed,cfg,n_random=4):
    warm,raw=ridge_warm_start(X,y,cfg['models']['ridge']['alpha'])
    attempts=[]
    for k in range(n_random):
        attempts.append(('random',seed+1009*k,None))
    attempts.append(('ridge_warm',seed,warm))
    states=[]
    for label,s,w0 in attempts:
        p=_fit_constrained(X,y,mechanism,s,cfg,w_init=w0)
        states.append({'label':label,'seed':int(s),'params':p})
    valid=[a for a in states if a['params']['success']]
    best=min(valid or states,key=lambda a:a['params']['training_loss'])
    state={'kind':'Constrained','cfg':cfg,'mechanism':mechanism,'params':best['params'],
           'success':best['params']['success'],'iterations':best['params']['iterations'],
           'warning':best['params']['message']}
    state['multistart']=[{'label':a['label'],'seed':a['seed'],'success':a['params']['success'],
                          'training_loss':a['params']['training_loss'],'iterations':a['params']['iterations'],
                          'message':a['params']['message']} for a in states]
    state['selected_start']=best['label']
    state['n_successful_starts']=len(valid)
    return state


def safe_cosine(a,b):
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float)
    den=np.linalg.norm(a)*np.linalg.norm(b)
    return float(np.dot(a,b)/den) if np.isfinite(den) and den>0 else np.nan


def estimand_metrics(values,w):
    v=np.asarray(values,dtype=float);w=np.asarray(w,dtype=float)
    q=positive_normalize(v)
    return {
        'positive_normalized_cosine':safe_cosine(q,w),
        'signed_cosine':safe_cosine(v,w),
        'centered_cosine':safe_cosine(v-v.mean(),w-w.mean()),
        'negative_raw_count':int(np.sum(v<0)),
        'positive_part_zero_sum':bool(np.clip(v,0,None).sum()==0),
    }
