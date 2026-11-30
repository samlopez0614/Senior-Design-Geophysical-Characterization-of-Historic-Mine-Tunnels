"""Finite rectangular void, split at horizontal clay/lower-host interface.
Newtonian volume integration: vertical integral analytic, horizontal Gauss quadrature.
z positive up; g positive down; units µGal.
"""
import itertools
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve_triangular, cholesky
from onyx_uncertainty import G,paths,station_uncertainty

def prism(obs,center,azimuth,length,width,bottom,top,contrast,order=6):
    if top<=bottom: return np.zeros(len(obs))
    if length<=0 or width<=0: raise ValueError('Positive dimensions required')
    # azimuth clockwise from north. Along and cross axes.
    t=np.radians(azimuth); u=np.array([np.sin(t),np.cos(t)]); v=np.array([np.cos(t),-np.sin(t)])
    x=(obs[:,:2]-center)@u; y=(obs[:,:2]-center)@v; z=obs[:,2]
    n,w=leggauss(order); edges=np.linspace(-length/2,length/2,int(np.ceil(length/2))+1)
    a=((edges[:-1,None]+edges[1:,None])/2+(edges[1:,None]-edges[:-1,None])/2*n).ravel()
    wa=((edges[1:,None]-edges[:-1,None])/2*w).ravel()
    b=n*width/2; wb=w*width/2
    r2=(x[:,None,None]-a[None,:,None])**2+(y[:,None,None]-b[None,None,:])**2
    val=1/np.sqrt(r2+(z[:,None,None]-top)**2)-1/np.sqrt(r2+(z[:,None,None]-bottom)**2)
    return G*contrast*1e8*np.sum(val*wa[None,:,None]*wb[None,None,:],axis=(1,2))

def void(obs,center,ground,depth,az,length,clay,rho,c,order=6):
    w,h=c['tunnel_width_m'],c['tunnel_height_m']
    if c['depth_definition'] not in ['center','roof']: raise ValueError('depth_definition must be center or roof')
    z=ground-depth-(h/2 if c['depth_definition']=='roof' else 0)
    bottom,top=z-h/2,z+h/2; contact=ground-clay
    g=prism(obs,center,az,length,w,bottom,min(top,contact),c['void_density_kgm3']-rho,order)
    g+=prism(obs,center,az,length,w,max(bottom,contact),top,c['void_density_kgm3']-c['clay_density_kgm3'],order)
    return g,top,bottom

def library_models(d,c):
    xy=d[['x_m','y_m']].to_numpy(); origin=xy.mean(axis=0); xy=xy-origin
    z=d.gps_ground_m.to_numpy(); obs=np.c_[xy,z+d.sensor_above_ground_m]
    coef=np.linalg.lstsq(np.c_[np.ones(len(xy)),xy],z,rcond=None)[0]
    params=[]; models=[]
    for dx,dy,depth,az,length,clay,rho in itertools.product(c['offsets_m'],c['offsets_m'],c['depths_m'],c['azimuths_deg'],c['lengths_m'],c['clay_thicknesses_m'],c['lower_host_densities_kgm3']):
        center=np.array([dx,dy]); ground=coef[0]+center@coef[1:]
        response,top,bottom=void(obs,center,ground,depth,az,length,clay,rho,c)
        # approximate burial check on a local fitted plane, including all rectangle corners.
        t=np.radians(az); u=np.array([np.sin(t),np.cos(t)]); v=np.array([np.cos(t),-np.sin(t)])
        corners=np.array([center+a*length/2*u+b*c['tunnel_width_m']/2*v for a,b in itertools.product([-1,1],repeat=2)])
        min_cover=(coef[0]+corners@coef[1:]-top).min()
        if min_cover<=0 or not np.isfinite(response).all(): continue
        params.append(dict(center_easting_m=origin[0]+dx,center_northing_m=origin[1]+dy,depth_m=depth,depth_definition=c['depth_definition'],azimuth_deg=az,length_m=length,clay_thickness_m=clay,lower_density_kgm3=rho,roof_z_m=top,bottom_z_m=bottom,min_plane_cover_m=min_cover,peak_absolute_ugal=response.min(),sampled_range_ugal=np.ptp(response)))
        models.append(response)
    if not models: raise ValueError('No buried candidate tunnels in current parameter grid')
    return xy,obs,origin,pd.DataFrame(params),np.array(models)

def projection(xy,C,background):
    B=np.ones((len(xy),1)) if background=='constant' else np.c_[np.ones(len(xy)),xy]
    L=cholesky(C,lower=True); W=solve_triangular(L,np.eye(len(xy)),lower=True)
    BW=W@B; Q=np.linalg.qr(BW,mode='reduced')[0]
    P=np.eye(len(xy))-Q@Q.T
    return B,W,P

def compare(grid,c):
    d,v,C=station_uncertainty(grid,c); _,out=paths(c)
    xy,obs,origin,params,models=library_models(d,c); y=d.observed_ugal.to_numpy()
    rng=np.random.default_rng(c['seed']); rows=[]; picks={}
    for noise,cov in [('local',np.diag(d.weight_sigma_ugal**2)),('correlated_stress',C)]:
      for bg in ['constant','plane']:
        B,W,P=projection(xy,cov,bg); A=P@W; yy=A@y; T=models@A.T
        norm=(T*T).sum(axis=1)
        # fixed physical amplitudes, no density multiplier fit; improvement vs background-only
        improvement=2*T@yy-norm
        best=int(np.argmax(improvement)); picks[(noise,bg)]=best
        params[f'delta_chi2_{noise}_{bg}']=improvement
        params[f'snr_{noise}_{bg}']=np.sqrt(norm)
        # Search-wide empirical false-positive threshold, same full template bank.
        n=c['monte_carlo_trials']
        N=rng.standard_normal((n,len(y)))@P
        null=(2*N@T.T-norm).max(axis=1)
        threshold=np.quantile(null,.95)
        for dep in c['depths_m']:
            ids=np.where(params.depth_m.to_numpy()==dep)[0]
            if not len(ids): continue
            # Uniform random draws from the enumerated models, not a geological prior.
            truth=rng.choice(ids,n,replace=True)
            sim=rng.standard_normal((n,len(y)))@P+T[truth]
            score=2*sim@T.T-norm
            recovered=score.argmax(axis=1); detected=score.max(axis=1)>threshold
            depth_ok=params.depth_m.to_numpy()[recovered]==dep
            rows.append(dict(noise=noise,background=bg,depth_m=dep,n_trials=n,n_templates=len(T),null_95_threshold=threshold,null_false_positive=np.mean(null>threshold),observed_max_delta_chi2=improvement[best],observed_exceeds_null=improvement[best]>threshold,detection_fraction=detected.mean(),detected_and_correct_depth_fraction=np.mean(detected&depth_ok),median_template_snr=np.median(np.sqrt(norm[ids]))))
    # Refit under individual signed correction alternatives (no claim that any is correct).
    B,W,P=projection(xy,np.diag(d.weight_sigma_ugal**2),'plane'); A=P@W; T=models@A.T; norm=(T*T).sum(axis=1)
    alternatives=[('baseline',np.zeros(len(y)))] + [(col,v[col].to_numpy()) for col in v if col.startswith(('tide','density','terrain_change')) or col=='outer_shell']
    stress=[]
    for name,delta in alternatives:
        score=2*T@(A@(y+delta))-norm; k=int(np.argmax(score))
        stress.append(dict(scenario=name,best_candidate=k,best_depth_m=params.depth_m.iloc[k],best_delta_chi2=score[k]))
    pd.DataFrame(stress).to_csv(out/f'{grid}_model_scenario_sensitivity.csv',index=False)
    params.to_csv(out/f'{grid}_tunnel_candidates.csv',index=False)
    results=pd.DataFrame(rows); results.to_csv(out/f'{grid}_synthetic_recovery.csv',index=False)
    best=picks[('local','plane')]; pred=models[best]
    B,W,P=projection(xy,np.diag(d.weight_sigma_ugal**2),'plane')
    beta0=np.linalg.lstsq(W@B,W@y,rcond=None)[0]
    beta1=np.linalg.lstsq(W@B,W@(y-pred),rcond=None)[0]
    fitted=B@beta1+pred
    # Show like-for-like residuals using the same GLS plane removal on data and prediction.
    def detrend(a): return a-B@np.linalg.lstsq(W@B,W@a,rcond=None)[0]
    residual=detrend(y); syn=detrend(pred); mis=residual-syn
    p=params.iloc[best]
    center=p[['center_easting_m','center_northing_m']].to_numpy(float)-origin
    ground=p.roof_z_m+p.depth_m-(c['tunnel_height_m']/2 if c['depth_definition']=='center' else 0)
    high,_,_=void(obs,center,ground,p.depth_m,p.azimuth_deg,p.length_m,p.clay_thickness_m,p.lower_density_kgm3,c,order=12)
    err=np.max(abs(pred-high))
    summary=dict(grid=grid,best_candidate=best,background_rmse_ugal=float(np.sqrt(np.mean((y-B@beta0)**2))),tunnel_plus_background_rmse_ugal=float(np.sqrt(np.mean((y-fitted)**2))),quadrature_max_difference_ugal=float(err),best_delta_chi2=float(p.delta_chi2_local_plane),stress_best_delta_chi2=float(params.delta_chi2_correlated_stress_plane.max()))
    pd.DataFrame([summary]).to_csv(out/f'{grid}_best_model_summary.csv',index=False)
    pd.concat([d[['line','station','gps_name','x_m','y_m','observed_ugal','weight_sigma_ugal']],pd.DataFrame(dict(model_absolute_ugal=pred,background_only_ugal=B@beta0,tunnel_plus_background_ugal=fitted,observed_plane_residual_ugal=residual,model_plane_residual_ugal=syn,misfit_ugal=mis))],axis=1).to_csv(out/f'{grid}_best_model_stations.csv',index=False)
    fig,ax=plt.subplots(1,3,figsize=(9,6),layout='constrained',sharex=True,sharey=True); lim=max(abs(residual).max(),abs(syn).max(),abs(mis).max(),1)
    for a,z,title in zip(ax,[residual,syn,mis],['Observed − plane','Tunnel − plane','Difference']):
        im=a.scatter(*xy.T,c=z,cmap='RdBu_r',vmin=-lim,vmax=lim,s=48); a.set_aspect('equal'); a.set_xlabel('East from grid mean (m)'); a.set_title(title)
        a.scatter(*xy[d.qc_flag].T,s=65,facecolors='none',edgecolors='black')
    t=np.radians(p.azimuth_deg); ends=center+np.array([-1,1])[:,None]*p.length_m/2*np.array([np.sin(t),np.cos(t)])
    ax[1].plot(*ends.T,'k--',lw=1,label='Trial tunnel axis'); ax[1].legend(fontsize=7)
    ax[0].set_ylabel('North from grid mean (m)'); fig.colorbar(im,ax=ax,label='µGal',shrink=.65)
    fig.suptitle(f'{grid.upper()} • best local-weight plane candidate, not a detection\n{p.depth_m:g} m {p.depth_definition} depth, {p.length_m:g} m length, {p.azimuth_deg:g}° azimuth')
    for ext in ['png','pdf']: fig.savefig(out/f'{grid}_model_comparison.{ext}',dpi=250)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    for (noise,bg),group in results.groupby(['noise','background']):
        ax[0].plot(group.depth_m,group.detection_fraction,'o-',label=f'{noise}, {bg}'); ax[1].plot(group.depth_m,group.detected_and_correct_depth_fraction,'o-',label=f'{noise}, {bg}')
    ax[0].set_title('Detection fraction'); ax[1].set_title('Detected + correct depth bin')
    for a in ax: a.set(xlabel=f'{c["depth_definition"].title()} depth (m)',ylim=(0,1.05),ylabel='Fraction of synthetic trials'); a.grid(alpha=.2)
    ax[1].legend(fontsize=7); fig.suptitle(f'{grid.upper()} • conditional injection/recovery, 5% search-wide null threshold')
    fig.savefig(out/f'{grid}_detectability.png',dpi=220); plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(10,4.8),layout='constrained')
    for dep,group in params.groupby('depth_m'):
        ax[0].scatter(np.full(len(group),dep),group.sampled_range_ugal,s=6,alpha=.15,color='#226a91')
    depth_summary=params.groupby('depth_m').sampled_range_ugal.median()
    ax[0].plot(depth_summary.index,depth_summary.values,'o-',c='#183951',label='Median trial')
    ax[0].set(xlabel=f'{c["depth_definition"].title()} depth (m)',ylabel='Sampled peak-to-peak (µGal)',title='Finite tunnel signal at actual stations'); ax[0].legend()
    ax[1].scatter(residual,syn,c=d.weight_sigma_ugal,cmap='viridis',s=35)
    lim=max(abs(residual).max(),abs(syn).max()); ax[1].plot([-lim,lim],[-lim,lim],'k--',lw=.8)
    ax[1].set(xlabel='Observed plane residual (µGal)',ylabel='Predicted plane residual (µGal)',title='Station-by-station comparison')
    fig.suptitle(f'{grid.upper()} • signals before interpolation; candidate comparison only')
    fig.savefig(out/f'{grid}_signal_amplitudes.png',dpi=220); plt.close(fig)
    return params,results,summary
