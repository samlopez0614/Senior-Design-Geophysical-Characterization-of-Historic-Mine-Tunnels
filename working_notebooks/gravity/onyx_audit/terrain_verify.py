"""Optional full rerun and independent Newtonian quadrature kernel checks."""
import numpy as np
from pathlib import Path
from numpy.polynomial.legendre import leggauss
from onyx_reduce import relief_gz, discover, run, Settings
import pandas as pd
import json
ROOT=Path(__file__).resolve().parent

def kernel_tests():
    nodes,w=leggauss(24); results=[]
    for surface in [-2.,0.,2.]:
        for obs in [(0.,0.,4.),(0.,0.,.5),(5.,0.,.5)]:
            x,y,z=obs; lo,hi=sorted([0.,surface]); X,Y,Z=np.meshgrid(3+nodes, nodes, (lo+hi)/2+nodes*(hi-lo)/2,indexing='ij'); W=w[:,None,None]*w[None,:,None]*w[None,None,:]*(hi-lo)/2
            expected=6.67430e-11*2670*np.sign(surface)*1e5*np.sum(W*(z-Z)/((x-X)**2+(y-Y)**2+(z-Z)**2)**1.5)
            actual=relief_gz(np.array([[2.,4.,-1.,1.]]),np.array([surface]),x,y,z,0.,2670.)
            results.append(dict(surface=surface,observation=str(obs),expected=expected,actual=actual,passed=abs(expected-actual)<1e-7))
    return pd.DataFrame(results)

def rerun():
    out=ROOT/'audit_results'/'rerun'; cfg=Settings(**json.loads((ROOT/'previous/qa.json').read_text())['settings']); run(discover(ROOT/'data'),out,cfg)
    rows=[]
    for grid in ['grid1','grid2']:
        a=pd.read_csv(ROOT/f'previous/{grid}_stations.csv').set_index(['line','station']); b=pd.read_csv(out/f'{grid}_stations.csv').set_index(['line','station']).reindex(a.index)
        for col in ['terrain_add_mgal','dem_corrected_relative_mgal']:
            err=(a[col]-b[col]).abs().max(); rows.append(dict(grid=grid,column=col,max_error_mgal=err,passed=bool(np.isfinite(err) and err<1e-6)))
    return pd.DataFrame(rows)
