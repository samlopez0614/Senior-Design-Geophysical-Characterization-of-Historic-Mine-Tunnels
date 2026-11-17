"""Display QC and the provisional DEM-corrected gravity without extending the grid."""
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
import pandas as pd


def load_grid(output, grid):
    p=Path(output)
    return pd.read_csv(p/f'{grid}_stations.csv'), pd.read_csv(p/f'{grid}_readings.csv',parse_dates=['timestamp'])


def figures(stations, readings, grid):
    d=stations.copy()
    d['local_x']=d.x_m-d.x_m.min()
    d['local_y']=d.y_m-d.y_m.min()
    fig, ax=plt.subplots(1,3,figsize=(13,3.7),layout='constrained')
    b=readings[readings.is_base]
    ax[0].scatter(b.timestamp,b.g_tide_mgal-b.g_tide_mgal.iloc[0],c=b.used.map({True:'tab:blue',False:'tab:red'}))
    ax[0].plot(readings.timestamp,readings.base_model_mgal-b.g_tide_mgal.iloc[0],lw=1.2)
    ax[0].set(xlabel='CG-5 clock time',ylabel='Base reading change (mGal)',title='Base visits and fit')
    ax[0].tick_params(axis='x',rotation=25)
    for line,sub in d.groupby('line'):
        sub=sub.sort_values('station')
        ax[1].plot(sub.local_x,sub.local_y,'o-',ms=3,label=f'L{line}')
        ax[1].annotate(str(sub.station.iloc[0]),(sub.local_x.iloc[0],sub.local_y.iloc[0]),fontsize=8)
    ax[1].set(xlabel='Local easting (m)',ylabel='Local northing (m)',title='Candidate CG-5 → GPS join')
    ax[1].set_aspect('equal')
    ax[1].legend(ncol=2,fontsize=7)
    q=ax[2].scatter(d.local_x,d.local_y,c=d.gps_minus_aligned_dem_m,cmap='coolwarm',
                    vmin=-.18,vmax=.18)
    ax[2].set(xlabel='Local easting (m)',ylabel='Local northing (m)',title='GPS − shifted DEM')
    ax[2].set_aspect('equal')
    fig.colorbar(q,ax=ax[2],label='Elevation difference (m)')
    fig.suptitle(f'{grid} | QC')
    stages=[('drift_relative_mgal','After linear base reduction'),('free_air_relative_mgal','Relative free-air'),
            ('simple_bouguer_relative_mgal','Simple Bouguer'),('dem_corrected_relative_mgal','DEM-corrected Bouguer')]
    fig2, ax2=plt.subplots(1,4,figsize=(14,4),layout='constrained')
    for axis,(col,title) in zip(ax2,stages):
        for line,sub in d.groupby('line'):
            sub=sub.sort_values('local_y')
            axis.plot(sub.local_y,sub[col],'.-',ms=4,lw=1,label=f'L{line}')
        axis.set(xlabel='Local northing (m)',title=title)
        axis.axhline(0,c='0.7',lw=.7)
    ax2[0].set_ylabel('Relative to grid base (mGal)')
    ax2[-1].legend(fontsize=7)
    fig2.suptitle(f'{grid} | Correction stages, individual y-limits')
    d=d[np.isfinite(d.dem_corrected_relative_mgal)].copy()
    x,y,g=[d[k].to_numpy() for k in ['local_x','local_y','dem_corrected_relative_mgal']]
    fig3=plt.figure(figsize=(11,5),layout='constrained')
    a=fig3.add_subplot(121)
    b=fig3.add_subplot(122,projection='3d')
    vmax=max(np.abs(g).max(),.001)
    cmap='RdBu_r'
    p=a.scatter(x,y,c=g,cmap=cmap,vmin=-vmax,vmax=vmax,edgecolors='0.25',linewidths=.3)
    tr=mtri.Triangulation(x,y)
    tri=tr.triangles
    loc=np.column_stack((x,y))[tri]
    edges=np.linalg.norm(loc-np.roll(loc,1,axis=1),axis=2)
    tr.set_mask(edges.max(axis=1)>4.0)  # no triangles bridging a >4 m gap on nominal 2 m grid
    if not np.all(tr.mask):
        b.plot_trisurf(tr,g,cmap=cmap,vmin=-vmax,vmax=vmax,alpha=.73,linewidth=.15)
    b.scatter(x,y,g,c=g,cmap=cmap,vmin=-vmax,vmax=vmax,s=13,depthshade=False)
    a.set(xlabel='Local easting (m)',ylabel='Local northing (m)',title='Observed stations')
    a.set_aspect('equal')
    b.set(xlabel='Local easting (m)',ylabel='Local northing (m)',zlabel='Relative gravity (mGal)',
          title='Gravity surface (not tunnel depth)')
    b.set_box_aspect((max(np.ptp(x),1),max(np.ptp(y),1),9))
    fig3.colorbar(p,ax=[a,b],shrink=.68,label='Relative gravity (mGal)')
    fig3.suptitle(f'{grid} | Provisional DEM-corrected Bouguer gravity')
    return fig,fig2,fig3


def export_figures(output):
    for grid in ('grid1','grid2'):
        imgs=figures(*load_grid(output,grid),grid)
        for name,fig in zip(('qc','stages','gravity_surface'),imgs):
            fig.savefig(Path(output)/f'{grid}_{name}.png',dpi=150)
            plt.close(fig)
