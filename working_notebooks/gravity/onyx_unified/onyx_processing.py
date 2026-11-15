"""Conservative Onyx gravity audit and provisional relative reductions."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from scipy.spatial import cKDTree

COLUMNS=['line','station','cg5_alt','gravity_mgal','sd_mgal','tilt_x','tilt_y','temp','tide','duration_s','rejected','time','excel_datetime','terrain','date']
FILES={'grid1':'cg5_1/T095927.TXT','grid2':'cg5_2/T095903.TXT'}
GPS='onyx_101726.csv'
DEMS=['Onyx_Merged_025m_UTM13N.tif','Onyx_Profile_Merged_DEM_UTM13N.tif','LD26201415.tif','LD26231415.tif','LD26261421.tif','LD26291415.tif']

def read_cg5(path):
    rows=[];meta={}
    for lineno,line in enumerate(Path(path).read_text(errors='replace').splitlines(),1):
        s=line.strip()
        if s.startswith('/'):
            m=re.match(r'/\s*([^:]+):\s*(.*)',s)
            if m:meta[m[1].strip()]=m[2].strip()
            continue
        v=s.split()
        if len(v)!=15:continue
        try: vals=list(map(float,v[:11]))
        except ValueError:continue
        rows.append(dict(zip(COLUMNS,vals+v[11:]),source_line=lineno))
    if not rows:raise ValueError(f'No readings in {path}')
    d=pd.DataFrame(rows)
    for c in ['line','station','duration_s','rejected']:d[c]=d[c].astype(int)
    d['timestamp']=pd.to_datetime(d.date+' '+d.time,errors='coerce')
    d['is_base']=d.line.eq(0)
    d['qc_high_sd']=d.sd_mgal.gt(.05)
    d['qc_large_tilt']=d[['tilt_x','tilt_y']].abs().gt(100).any(axis=1)
    return d,meta

def gps_data(path):
    g=pd.read_csv(path)
    g['grid']=g.Name.str.extract(r'^(grid[12])_')
    g['seq']=pd.to_numeric(g.Name.str.extract(r'^grid[12]_(\d+)$')[0],errors='coerce')
    return g

def sample_dem(g,path):
    with rasterio.open(path) as d:
        x,y=Transformer.from_crs('EPSG:4326',d.crs,always_xy=True).transform(g.Longitude.to_numpy(),g.Latitude.to_numpy())
        v=np.ma.array(list(d.sample(zip(x,y),masked=True)))[:,0].filled(np.nan)
        return np.asarray(x),np.asarray(y),np.asarray(v,float),{'crs':str(d.crs),'pixel_m':tuple(d.res),'nodata':str(d.nodata)}

def dem_audit(g,paths):
    rows=[];samples={}
    for path in paths:
        if not Path(path).exists():continue
        x,y,z,info=sample_dem(g,path)
        samples[Path(path).name]=(x,y,z)
        valid=np.isfinite(z)
        delta=g['Ellipsoidal height'].to_numpy()-z
        offset=np.nanmedian(delta) if valid.any() else np.nan
        residual=delta-offset
        rows.append(dict(dem=Path(path).name,**info,valid=int(valid.sum()),total=len(g),median_gps_ellip_minus_dem_m=offset,aligned_residual_rmse_m=float(np.sqrt(np.nanmean(residual**2))) if valid.any() else np.nan,aligned_residual_p95_abs_m=float(np.nanpercentile(abs(residual),95)) if valid.any() else np.nan))
    return pd.DataFrame(rows),samples

def apparent_drift(d):
    """ONLY if beginning and end line-0 observations represent same physical base."""
    b=d[d.is_base].sort_values('timestamp')
    first=b[b.station==0];last=b[b.station==1]
    if first.empty or last.empty:raise ValueError('Missing start/end base groups')
    t0=first.timestamp.mean();t1=last.timestamp.mean()
    g0=first.gravity_mgal.median();g1=last.gravity_mgal.median()
    hours=(t1-t0).total_seconds()/3600
    if hours<=0:raise ValueError('Base time order invalid')
    rate=(g1-g0)/hours
    out=d.copy()
    out['apparent_base_change_mgal']=rate*(out.timestamp-t0).dt.total_seconds()/3600
    out['relative_apparent_drift_removed_mgal']=out.gravity_mgal-out.apparent_base_change_mgal-g0
    return out,{'start_base_mgal':g0,'end_base_mgal':g1,'apparent_rate_mgal_h':rate,'base_change_mgal':g1-g0}

def stations(d):
    survey=d[~d.is_base]
    return survey.groupby(['line','station'],as_index=False).agg(relative_mgal=('relative_apparent_drift_removed_mgal','median'),raw_mgal=('gravity_mgal','median'),n=('gravity_mgal','size'),median_sd_mgal=('sd_mgal','median'),max_tilt_x=('tilt_x',lambda v:np.max(np.abs(v))),max_tilt_y=('tilt_y',lambda v:np.max(np.abs(v))),high_sd=('qc_high_sd','any'),large_tilt=('qc_large_tilt','any'))

def provisional_mapping(st,g,grid):
    """GPS order is NOT field-verified. Grid2 line4 station0 is excluded."""
    st=st.copy()
    st['seq']=np.where((st.station>=1)&(st.station<=11),(st.line-1)*11+st.station,np.nan)
    if grid=='grid2':st.loc[st.line==4,'seq']=np.nan
    cols=['seq','Name','Longitude','Latitude','Ellipsoidal height','Elevation RMS','Solution status']
    return st.merge(g[g.grid==grid][cols],on='seq',how='left',validate='many_to_one')

def provisional_height_correction(st):
    st=st.copy()
    h=st['Ellipsoidal height']
    st['free_air_relative_mgal']=.3086*(h-h.median())
    st['simple_bouguer_relative_mgal']=-.04193*2.67*(h-h.median())
    st['provisional_slab_mgal']=st.relative_mgal+st.free_air_relative_mgal+st.simple_bouguer_relative_mgal
    return st

def plot_stations_3d(st,column='relative_mgal',title='Provisional relative gravity'):
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import Axes3D  # noqa
    v=st.dropna(subset=['Longitude','Latitude','Ellipsoidal height',column])
    if v.empty:raise ValueError('No mapped stations')
    x,y=Transformer.from_crs(4326,26913,always_xy=True).transform(v.Longitude,v.Latitude)
    x=np.asarray(x);y=np.asarray(y);z=v['Ellipsoidal height'].to_numpy()
    fig=plt.figure(figsize=(11,7));ax=fig.add_subplot(111,projection='3d')
    p=ax.scatter(x-x.min(),y-y.min(),z-z.min(),c=v[column],cmap='coolwarm',s=42)
    fig.colorbar(p,ax=ax,shrink=.7,label=f'{column} (mGal)')
    ax.set(xlabel='Relative easting (m)',ylabel='Relative northing (m)',zlabel='Relative GPS height (m)',title=title+' — points only')
    return fig
