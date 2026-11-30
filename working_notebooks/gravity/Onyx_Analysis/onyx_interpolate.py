"""Observed and estimated maps. Never replace measured station gravity."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.spatial import Delaunay, distance
from onyx_uncertainty import paths, station_uncertainty

def idw(x,y,q,w,c,mask=True):
    r=distance.cdist(q,x)
    a=w[None,:]/(r**2+c['idw_softening_m']**2)**(c['idw_power']/2)
    a/=a.sum(axis=1,keepdims=True)
    pred=a@y
    if mask:
        ok=(Delaunay(x).find_simplex(q)>=0)&(r.min(axis=1)<=c['max_support_distance_m'])
        pred[~ok]=np.nan
    return pred,a

def comparison(grid,c):
    d,v,C=station_uncertainty(grid,c); _,out=paths(c)
    origin=d[['x_m','y_m']].min().to_numpy()
    x=d[['x_m','y_m']].to_numpy()-origin; y=d.observed_ugal.to_numpy()
    ok=~d.exclude_comparison.to_numpy(); w=d.relative_weight.to_numpy()
    xx,yy=np.meshgrid(np.arange(0,x[:,0].max()+c['map_pixel_m'],c['map_pixel_m']),np.arange(0,x[:,1].max()+c['map_pixel_m'],c['map_pixel_m']))
    q=np.c_[xx.ravel(),yy.ravel()]
    methods=[('A | All stations, unweighted',np.ones(len(d),bool),np.ones(len(d))),('B | Uncertainty-weighted',np.ones(len(d),bool),w),('C | Exclusion sensitivity',ok,np.ones(len(d)))]
    maps=[]; cv=[]
    for name,inc,weights in methods:
        pred,a=idw(x[inc],y[inc],q,weights[inc],c); maps.append(pred)
        for line in sorted(d.line.unique()):
            test=d.line.eq(line).to_numpy(); train=inc&~test
            # Common held-out target stations for comparisons, including flagged ones;
            # score only inside training hull, within support radius.
            pred,_=idw(x[train],y[train],x[test],weights[train],c)
            for i,p in zip(np.flatnonzero(test),pred):
                cv.append(dict(method=name,line=line,station=d.station.iloc[i],qc_flag=d.qc_flag.iloc[i],prediction_ugal=p,observed_ugal=y[i],error_ugal=p-y[i]))
    cv=pd.DataFrame(cv); cv.to_csv(out/f'{grid}_heldout_lines.csv',index=False)
    summary=cv.groupby('method').error_ugal.agg(n='count',rmse=lambda z:np.sqrt(np.nanmean(z*z)),mae=lambda z:np.nanmean(abs(z))).reset_index()
    # Common supported targets across methods; fair RMSE comparison.
    pivot=cv.pivot(index=['line','station'],columns='method',values='error_ugal').dropna()
    summary['common_n']=len(pivot); summary['common_rmse_ugal']=summary.method.map(np.sqrt((pivot**2).mean()))
    summary.to_csv(out/f'{grid}_cv_summary.csv',index=False)
    # Shared scale between maps and observation for this grid; separate bases prohibit common zero.
    lim=max(abs(y).max(),1)
    fig,ax=plt.subplots(1,4,figsize=(12,6),layout='constrained',sharex=True,sharey=True)
    def overlays(a):
        a.scatter(*x.T,s=8,c='black',alpha=.65)
        a.scatter(*x[d.qc_flag].T,s=34,facecolors='none',edgecolors='black',linewidths=.9,label='QC flag')
        a.set_aspect('equal'); a.set_xlabel('Local east (m)')
    im=ax[0].scatter(*x.T,c=y,cmap='RdBu_r',vmin=-lim,vmax=lim,s=50); overlays(ax[0]); ax[0].set_title('Observed stations\n(no interpolation)'); ax[0].set_ylabel('Local north (m)')
    for a,p,(name,inc,_) in zip(ax[1:],maps,methods):
        a.pcolormesh(xx,yy,p.reshape(xx.shape),cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto'); overlays(a); a.set_title(name,fontsize=10)
        if not inc.all(): a.scatter(*x[~inc].T,marker='x',s=45,c='black',label='Excluded from surface')
    ax[2].spines[:].set_color('#008575'); ax[2].spines[:].set_linewidth(2)
    ax[-1].legend(loc='upper center',bbox_to_anchor=(.5,-.10),fontsize=7)
    fig.colorbar(im,ax=ax,label='Relative DEM-corrected gravity (µGal)',shrink=.8)
    fig.suptitle(f'{grid.upper()} • provisional observation and three map estimates')
    for ext in ['png','pdf']: fig.savefig(out/f'{grid}_gravity_comparison.{ext}',dpi=250)
    plt.close(fig)
    # Standalone preferred-method figure (same scale as comparison).
    fig,axis=plt.subplots(figsize=(5.8,7),layout='constrained')
    im=axis.pcolormesh(xx,yy,maps[1].reshape(xx.shape),cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto')
    overlays(axis); axis.set_ylabel('Local north (m)'); axis.legend(loc='best',fontsize=8)
    axis.set_title(f'{grid.upper()} | Uncertainty-weighted gravity\nProvisional IDW estimate; points are observations')
    fig.colorbar(im,ax=axis,label='Relative DEM-corrected gravity (µGal)',shrink=.8)
    for ext in ['png','pdf']: fig.savefig(out/f'{grid}_weighted_primary.{ext}',dpi=300)
    plt.close(fig)
    # Primary weighted surface + local-only propagated variance; not prediction error.
    p,a=idw(x,y,q,w,c); sig=np.sqrt((a*a)@(d.weight_sigma_ugal.to_numpy()**2)); sig[~np.isfinite(p)]=np.nan
    fig,ax=plt.subplots(1,4,figsize=(12,6),layout='constrained',sharex=True,sharey=True)
    cols=['repeat_sd_ugal','weight_sigma_ugal','scenario_max_abs_ugal']
    titles=['Repeat scatter','Local weight σ proxy','Largest scenario change']
    for axis,col,title in zip(ax[:3],cols,titles):
        im=axis.scatter(*x.T,c=d[col],cmap='viridis',s=52); overlays(axis); axis.set_title(title,fontsize=10); fig.colorbar(im,ax=axis,label='µGal',shrink=.55)
    im=ax[3].pcolormesh(xx,yy,sig.reshape(xx.shape),cmap='viridis',shading='auto'); overlays(ax[3]); ax[3].set_title('Weighted local-only\npropagated proxy',fontsize=10); fig.colorbar(im,ax=ax[3],label='µGal',shrink=.55)
    ax[0].set_ylabel('Local north (m)'); fig.suptitle(f'{grid.upper()} • uncertainty components (not calibrated confidence intervals)')
    for ext in ['png','pdf']: fig.savefig(out/f'{grid}_uncertainty.{ext}',dpi=250)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(8,6),layout='constrained')
    diffs=[maps[1]-maps[0],maps[2]-maps[1]]; dl=max(1,np.nanmax(np.abs(diffs)))
    for axis,delta,title in zip(ax,diffs,['Weighted − unweighted','Excluded − weighted']):
        im=axis.pcolormesh(xx,yy,delta.reshape(xx.shape),cmap='RdBu_r',vmin=-dl,vmax=dl,shading='auto'); overlays(axis); axis.set_title(title)
    fig.colorbar(im,ax=ax,label='Difference (µGal)'); fig.savefig(out/f'{grid}_map_sensitivity.png',dpi=220); plt.close(fig)
    fig,ax=plt.subplots(1,5,figsize=(14,4),sharey=True,layout='constrained')
    for line,axis in zip(sorted(d.line.unique()),ax):
        s=d[d.line==line].sort_values('y_m'); xxline=s.y_m-origin[1]
        axis.errorbar(xxline,s.observed_ugal,yerr=s.weight_sigma_ugal,fmt='o-',ms=3,c='#24658b',lw=.8)
        axis.scatter(xxline[s.qc_flag],s.observed_ugal[s.qc_flag],s=45,facecolors='none',edgecolors='#b35d25'); axis.set_title(f'Line {line}'); axis.set_xlabel('Local north (m)')
    ax[0].set_ylabel('Relative gravity (µGal)'); fig.suptitle(f'{grid.upper()} • observed profiles ± local weight proxy'); fig.savefig(out/f'{grid}_profiles.png',dpi=220); plt.close(fig)
    pd.DataFrame(dict(easting_m=q[:,0]+origin[0],northing_m=q[:,1]+origin[1],unweighted_ugal=maps[0],weighted_ugal=maps[1],excluded_ugal=maps[2],weighted_local_proxy_ugal=sig)).to_csv(out/f'{grid}_map_estimates.csv',index=False)
    r=pd.read_csv(out/f'{grid}_reading_uncertainty.csv')
    rr=r.loc[~r.is_base].copy()
    fig,ax=plt.subplots(2,1,figsize=(11,5.8),layout='constrained',sharex=True)
    t=pd.to_datetime(rr.timestamp); flag=rr.is_flagged
    ax[0].scatter(t,rr.sd_mgal*1000,c=np.where(flag,'#b35d25','#24658b'),s=12)
    ax[0].set_ylabel('Instrument SD (µGal)'); ax[0].set_title('Within-reading instrument variability (not station error)')
    ax[1].errorbar(t,rr.reading_minus_station_median_ugal,yerr=rr.reading_local_proxy_ugal,fmt='.',ms=3,elinewidth=.5,alpha=.5,c='#24658b')
    ax[1].scatter(t[flag],rr.loc[flag,'reading_minus_station_median_ugal'],s=20,facecolors='none',edgecolors='#b35d25',label='Flagged reading')
    ax[1].axhline(0,c='k',lw=.7); ax[1].set_ylabel('Reading − station median (µGal)'); ax[1].set_xlabel('CG-5 clock time'); ax[1].legend()
    fig.suptitle(f'{grid.upper()} • individual acquisition quality and local scatter proxy')
    fig.savefig(out/f'{grid}_reading_qc.png',dpi=200); plt.close(fig)
    return summary
