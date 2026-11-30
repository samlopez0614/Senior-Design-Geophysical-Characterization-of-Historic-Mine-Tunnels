"""Supplement to Onyx_Analysis: geometry-constrained forward modeling, no inversion."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from onyx_uncertainty import config, station_uncertainty, ROOT
from onyx_forward import compare, void, projection

OUT=ROOT/'presentation_centered'
OUT.mkdir(exist_ok=True)
BASE=config()
GRIDS=['grid1','grid2']
colors=['#0072B2','#D55E00']
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','savefig.facecolor':'white'})

def save(fig,name):
    for ext in ['png','pdf']:
        fig.savefig(OUT/f'{name}.{ext}',dpi=300,bbox_inches='tight')
    plt.close(fig)

def line_orientation(d):
    angles=[]
    for _,line in d.groupby('line'):
        xy=line[['x_m','y_m']].to_numpy()
        _,_,v=np.linalg.svd(xy-xy.mean(axis=0),full_matrices=False)
        angles.append(np.arctan2(v[0,0],v[0,1]))
    return (np.degrees(np.angle(np.exp(2j*np.array(angles)).mean())/2)+90)%180-90

def main():
    geom=[]; ds=[]; trials=[]; broad_trials=[]; paramsets=[]; configs={}
    for g in GRIDS:
        d,_,_=station_uncertainty(g,{**BASE,'output_dir':'presentation_centered/qc'})
        line=line_orientation(d); axis=(line+90)%180
        c={**BASE,'output_dir':f'presentation_centered/{g}_constrained','azimuths_deg':[(axis+a)%180 for a in [-15,0,15]],'offsets_m':[-1,0,1],'monte_carlo_trials':1200}
        configs[g]=c
        print(g, 'line',line,'tunnel',axis,flush=True)
        p,r,s=compare(g,c)
        print(g,'constrained',len(p),flush=True)
        bp,br,bs=compare(g,{**BASE,'output_dir':f'presentation_centered/{g}_broad','monte_carlo_trials':1200})
        r['grid']=g; br['grid']=g
        trials.append(r); broad_trials.append(br); paramsets.append(p)
        xy=d[['x_m','y_m']].to_numpy(); origin=xy.mean(axis=0); xy-=origin
        t=np.deg2rad(line); u=np.array([np.sin(t),np.cos(t)])
        t=np.deg2rad(axis); v=np.array([np.sin(t),np.cos(t)])
        geom.append(dict(grid=g,line_axis_deg=line%180,tunnel_axis_deg=axis,center_easting_m=origin[0],center_northing_m=origin[1],n_templates=len(p),broad_templates=len(bp)))
        ds.append((d,xy,u,v))
    (OUT/'geometry_configs.json').write_text(json.dumps(configs,indent=2))
    pd.DataFrame(geom).to_csv(OUT/'survey_geometry.csv',index=False)
    rr=pd.concat(trials,ignore_index=True); bb=pd.concat(broad_trials,ignore_index=True)
    rr.to_csv(OUT/'constrained_recovery.csv',index=False); bb.to_csv(OUT/'broad_recovery.csv',index=False)
    # Geometry: no surveyed centerline implied.
    fig,ax=plt.subplots(1,2,figsize=(9,6),layout='constrained')
    for a,(d,xy,u,v),g in zip(ax,ds,GRIDS):
        for l in sorted(d.line.unique()):
            ids=np.where(d.line==l)[0]; ids=ids[np.argsort(xy[ids]@u)]
            a.plot(*xy[ids].T,'-',color='#bcc6d0',lw=1)
        a.scatter(*xy.T,s=25,c='#245272',label='Observed stations')
        a.scatter(*xy[d.qc_flag].T,s=77,facecolors='none',edgecolors='#d55e00',lw=1.5,label='QC flagged')
        ends=np.array([-12,12])[:,None]*v
        a.plot(*ends.T,'--',color='#202020',lw=1.6,label='Nominal tunnel axis')
        a.fill(*np.vstack([ends+1.4*u,(ends-1.4*u)[::-1]]).T,color='gray',alpha=.12,label='Illustrative center zone')
        a.plot(0,0,'+',color='black',ms=12,mew=2)
        a.set(title=f'{g.upper()} | axis {geom[GRIDS.index(g)]["tunnel_axis_deg"]:.1f}°',xlabel='Easting from station centroid (m)',ylabel='Northing from station centroid (m)',aspect='equal')
        a.grid(alpha=.15)
    ax[1].legend(loc='upper center',bbox_to_anchor=(.5,-.15),fontsize=9)
    fig.suptitle('Survey alignment relative to the hypothesized tunnel\nAxis inferred from intended perpendicular crossings; not surveyed',fontsize=14)
    save(fig,'01_survey_geometry')
    # Three measured interpolators, shared numerical scale across all panels;
    # independently base-relative zero retained.
    ms=[pd.read_csv(ROOT/'outputs'/f'{g}_map_estimates.csv') for g in GRIDS]
    vals=np.concatenate([m[k].dropna().values for m in ms for k in ['unweighted_ugal','weighted_ugal','excluded_ugal']])
    lim=np.ceil(np.abs(vals).max()/10)*10
    fig,ax=plt.subplots(2,3,figsize=(11,10),layout='constrained')
    for i,(g,m,(d,xy,u,v)) in enumerate(zip(GRIDS,ms,ds)):
        origin=d[['x_m','y_m']].mean().to_numpy()
        for j,(k,title) in enumerate(zip(['unweighted_ugal','weighted_ugal','excluded_ugal'],['A · all stations','B · uncertainty weighted','C · exclusion sensitivity'])):
            a=ax[i,j]; pivot=m.pivot(index='northing_m',columns='easting_m',values=k)
            im=a.pcolormesh(pivot.columns-origin[0],pivot.index-origin[1],pivot.values,cmap='RdBu_r',vmin=-lim,vmax=lim,shading='nearest')
            a.scatter(*xy.T,s=8,c='black',alpha=.55)
            a.scatter(*xy[d.qc_flag].T,s=36,facecolors='none',edgecolors='#111111',lw=.8)
            ends=np.array([-7,7])[:,None]*v
            a.plot(*ends.T,'k--',lw=1)
            a.set_title(title); a.set_aspect('equal')
            if j==0:a.set_ylabel(f'{g.upper()}\nNorth (m)')
            if i==1:a.set_xlabel('East (m)')
    fig.colorbar(im,ax=ax,label='Base-relative gravity (µGal); separate grid reference zeros',shrink=.7)
    fig.suptitle('Observed gravity: sensitivity to uncertain stations\nOpen circles = flagged stations; dashed axis = hypothesis',fontsize=15)
    save(fig,'02_gravity_methods')
    # Primary weighted map on a shared numerical scale for both grids.
    fig,ax=plt.subplots(1,2,figsize=(8.5,7),layout='constrained')
    for a,g,m,(d,xy,u,v) in zip(ax,GRIDS,ms,ds):
        origin=d[['x_m','y_m']].mean().to_numpy()
        pivot=m.pivot(index='northing_m',columns='easting_m',values='weighted_ugal')
        im=a.pcolormesh(pivot.columns-origin[0],pivot.index-origin[1],pivot.values,cmap='RdBu_r',vmin=-lim,vmax=lim,shading='nearest')
        a.scatter(*xy.T,s=13,c='black',alpha=.6)
        a.scatter(*xy[d.qc_flag].T,s=55,facecolors='none',edgecolors='#222',lw=1)
        ends=np.array([-7,7])[:,None]*v
        a.plot(*ends.T,'k--',lw=1.2)
        a.set(title=g.upper(),aspect='equal',xlabel='East from centroid (m)',ylabel='North from centroid (m)')
    fig.colorbar(im,ax=ax,label='Base-relative gravity (µGal); separate grid reference zeros',shrink=.75)
    fig.suptitle('Primary interpretation: uncertainty-weighted gravity\nOpen circles = flagged stations; dashed axis = hypothesis',fontsize=15)
    save(fig,'06_weighted_gravity_primary')
    # Local proxy and systematic correction sensitivity; distinct concepts.
    fig,ax=plt.subplots(2,2,figsize=(8,9),layout='constrained')
    for j,(k,title) in enumerate([('weight_sigma_ugal','Local weight proxy'),('scenario_max_abs_ugal','Largest individual scenario shift')]):
        mx=max(d[k].max() for d,_,_,_ in ds)
        for i,(g,(d,xy,u,v)) in enumerate(zip(GRIDS,ds)):
            a=ax[i,j]; im=a.scatter(*xy.T,c=d[k],cmap='magma',vmin=0,vmax=mx,s=70,edgecolors='black',lw=.3)
            a.scatter(*xy[d.qc_flag].T,s=115,facecolors='none',edgecolors='#009c95',lw=1.2)
            a.set(title=f'{g.upper()} · {title}',aspect='equal',xlabel='East (m)',ylabel='North (m)')
            fig.colorbar(im,ax=a,label='µGal')
    fig.suptitle('Uncertainty is spatially variable\nProxies and sensitivity scenarios, not calibrated confidence limits',fontsize=14)
    save(fig,'03_uncertainty')
    # Residual observations and predictions at actual station locations; same local GLS plane operator.
    fig,ax=plt.subplots(2,1,figsize=(10,7),layout='constrained',sharex=True)
    prof=[]
    for a,g,(d,xy,u,v),info in zip(ax,GRIDS,ds,geom):
        C=np.diag(d.weight_sigma_ugal**2); B,W,_=projection(xy,C,'plane')
        R=np.eye(len(d))-B@np.linalg.pinv(W@B)@W
        y=R@d.observed_ugal.to_numpy(); sig=np.sqrt(np.maximum(0,np.diag(R@C@R.T)))
        distance=xy@u
        zz=d.gps_ground_m.to_numpy(); ground=np.linalg.lstsq(np.c_[np.ones(len(xy)),xy],zz,rcond=None)[0][0]
        obs=np.c_[xy,zz+d.sensor_above_ground_m]
        a.errorbar(distance,y,yerr=sig,fmt='none',ecolor='#9aaab7',alpha=.55,zorder=1)
        a.scatter(distance[~d.qc_flag],y[~d.qc_flag],c='#263d55',s=25,label='Measured station')
        a.scatter(distance[d.qc_flag],y[d.qc_flag],facecolors='none',edgecolors='#d55e00',s=48,label='QC flagged')
        for dep,col in zip(BASE['depths_m'],['#009E73','#0072B2','#CC79A7']):
            pred,_,_=void(obs,np.zeros(2),ground,dep,info['tunnel_axis_deg'],30,2,2670,BASE)
            res=R@pred
            a.scatter(distance,res,marker='_',s=45,color=col,label=f'{dep:g} m model')
            for idx in range(len(d)):
                prof.append(dict(grid=g,line=d.line.iloc[idx],station=d.station.iloc[idx],cross_distance_m=distance[idx],observed_residual_ugal=y[idx],residual_local_proxy_ugal=sig[idx],depth_m=dep,model_residual_ugal=res[idx]))
        a.axvline(0,color='#444',ls='--',lw=1); a.axhline(0,color='#999',lw=.7)
        a.set(ylabel='Plane residual (µGal)',title=f'{g.upper()} | projected onto crossing direction')
        a.grid(alpha=.15)
    ax[0].legend(ncol=3,fontsize=9,loc='upper right')
    ax[-1].set_xlabel('Signed perpendicular distance from nominal tunnel axis (m)')
    fig.suptitle('Can the measured gravity resolve a centered tunnel?\nStation predictions: 1.524 m square void, 30 m length, 2 m clay, 2670 kg/m³ lower host',fontsize=14)
    save(fig,'04_cross_tunnel_profiles')
    pd.DataFrame(prof).to_csv(OUT/'cross_tunnel_profiles.csv',index=False)
    # Conditional recovery and model contrast
    fig,ax=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
    for i,(g,p) in enumerate(zip(GRIDS,paramsets)):
        s=p.groupby('depth_m').sampled_range_ugal.agg(['min','median','max'])
        dep=s.index.to_numpy(float); med=s['median'].to_numpy(float)
        ax[0].plot(dep,med,'o-',color=colors[i],label=g.upper())
        ax[0].fill_between(dep,s['min'].to_numpy(float),s['max'].to_numpy(float),alpha=.13,color=colors[i])
        for noise,style in [('local','--'),('correlated_stress','-')]:
            a=rr[(rr.grid==g)&(rr.noise==noise)&(rr.background=='plane')]
            ax[1].plot(a.depth_m,a.detection_fraction*100,marker='o',ls=style,color=colors[i],label=f'{g.upper()} · '+('local only' if noise=='local' else 'correlated stress'))
    ax[0].set(xlabel='Tunnel center depth (m)',ylabel='Sampled peak-to-peak (µGal)',title='Expected gravity signal')
    ax[1].axhline(5,color='gray',lw=.8,ls=':',label='Null false-positive target')
    ax[1].set(xlabel='Tunnel center depth (m)',ylabel='Synthetic trials detected (%)',title='Conditional search recovery',ylim=(0,100))
    for a in ax:a.set_xticks(BASE['depths_m']); a.grid(alpha=.2); a.legend(fontsize=9)
    fig.suptitle('Centered, perpendicular scenarios: detectability at actual stations\n±15° azimuth, ±1 m E/N center; planar background; 1,200 trials per depth/noise case',fontsize=14)
    save(fig,'05_detectability')
    print(rr[rr.background.eq('plane')].to_string(index=False))
    print(bb[bb.background.eq('plane')].to_string(index=False))
    for g,p in zip(GRIDS,paramsets):print(g,p.groupby('depth_m').sampled_range_ugal.agg(['min','median','max']))
if __name__=='__main__':
    main()
