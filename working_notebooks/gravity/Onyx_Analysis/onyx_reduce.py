"""Provisional relative microgravity reduction for the October Onyx survey."""
from __future__ import annotations
import argparse
from dataclasses import dataclass, asdict
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from pyproj import CRS, Transformer
import harmonica as hm
from choclo.constants import GRAVITATIONAL_CONST

FIELDS = ('line station cg5_alt_m grav_mgal sd_mgal tilt_x tilt_y temp tide_dump_mgal '
          'duration_s rejected time decimal_day onboard_terrain_mgal date').split()
STEMS = {'grid1':'T095927', 'grid2':'T095903', 'gps':'onyx_101726',
         'dem':'Onyx_Profile_Merged_DEM_UTM13N', 'audit_dem':'Onyx_Merged_025m_UTM13N'}
RADII = (32, 64, 128, 256, 384)  # square half widths about one fixed site center per grid, m
BLOCKS = (1, 2, 4, 8, 16)
LAT_CRS = "EPSG:4326"  # assumed for Reach "Global CS"; check realization in field metadata


@dataclass(frozen=True)
class Settings:
    density_kgm3: float = 2670.
    sensor_height_m: float = 0.30  # illustrative, not a measured Onyx value
    base_sensor_height_m: float | None = None  # defaults to same setup height
    mapping: str = 'candidate'
    tide_mode: str = 'as_recorded'  # add_dump/subtract_dump only after independent confirmation
    reject_flagged: bool = False
    grid1_open_late_only: bool = False
    target_mgal: float = 0.020  # example QC budget, not a validated threshold


def discover(directory):
    """Accept original names or ChatGPT upload suffixes. Never silently select duplicates."""
    result = {}
    for key, stem in STEMS.items():
        suffix = '.csv' if key == 'gps' else '.TXT' if key.startswith('grid') else '.tif'
        candidates = [p for p in Path(directory).rglob('*') if p.is_file() and
                      p.suffix.lower() == suffix.lower() and
                      re.fullmatch(re.escape(stem) + r'(?:\s*\(\d+\))?', p.stem, re.I)]
        if not candidates and key == 'audit_dem':
            continue
        if len(candidates) != 1:
            raise ValueError(f'Expected one {stem}{suffix} under {directory}; found {candidates}. '
                             'Use explicit file paths with run(files, output, settings).')
        result[key] = candidates[0]
    return result


def read_cg5(path):
    entries, meta = [], {}
    for n, line in enumerate(Path(path).read_text().splitlines(), 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith('/'):
            if ':' in line:
                k, v = line[1:].split(':', 1)
                meta[k.strip()] = v.strip()
            continue
        values = line.split()
        if len(values) != len(FIELDS):
            raise ValueError(f'{path}:{n}: expected 15 CG-5 fields, found {len(values)}')
        entries.append(dict(zip(FIELDS, values), source_row=n))
    d = pd.DataFrame(entries)
    if d.empty:
        raise ValueError(f'{path}: no readings')
    for name in set(FIELDS)-{'time','date'}:
        d[name] = pd.to_numeric(d[name], errors='raise')
        if not np.isfinite(d[name]).all():
            raise ValueError(f'{path}: nonfinite {name}')
    for name in ('line','station','duration_s','rejected'):
        if (d[name] % 1 != 0).any():
            raise ValueError(f'{path}: non-integer {name}')
        d[name] = d[name].astype(int)
    d['timestamp'] = pd.to_datetime(d.date+' '+d.time, format='%Y/%m/%d %H:%M:%S')
    d['is_base'] = d.line.eq(0)
    d['flag_sd'] = d.sd_mgal.gt(.05)
    d['flag_tilt'] = d[['tilt_x','tilt_y']].abs().max(axis=1).gt(100)
    d['flag_reject_fraction'] = d.rejected.div(d.duration_s*6).gt(.10)
    return d, meta


def reduce_readings(d, grid, meta, s):
    d = d.copy()
    if meta.get('Survey name','').lower() != 'onyx'+grid:
        raise ValueError(f'{grid}: survey-name mismatch in CG-5 header')
    if s.tide_mode != 'as_recorded' and meta.get('Tide Correction','').upper() == 'YES':
        raise ValueError(f'{grid}: CG-5 header already indicates applied tide correction')
    if meta.get('Terrain Corr.','').upper() == 'YES' or d.onboard_terrain_mgal.ne(0).any():
        raise ValueError(f'{grid}: audit onboard terrain correction before applying DEM model')
    d['used'] = True
    if s.reject_flagged:
        d['used'] &= ~d[['flag_sd','flag_tilt','flag_reject_fraction']].any(axis=1)
    if grid == 'grid1' and s.grid1_open_late_only:
        d.loc[d.is_base & d.station.eq(0) & d.time.lt('10:48:00'), 'used'] = False
    tide_sign = {'as_recorded':0, 'add_dump':1, 'subtract_dump':-1}[s.tide_mode]
    d['applied_tide_mgal'] = tide_sign * d.tide_dump_mgal
    d['g_tide_mgal'] = d.grav_mgal+d.applied_tide_mgal
    b = d[d.is_base & d.used]
    a, z = (b[b.station.eq(i)] for i in (0,1))
    if min(len(a),len(z)) < 2 or set(b.station) != {0,1}:
        raise ValueError(f'{grid}: need at least two used readings at each base visit')
    t0, t1 = a.timestamp.median(), z.timestamp.median()
    hrs = (t1-t0).total_seconds()/3600
    sv = d.loc[~d.is_base,'timestamp']
    if hrs <= 0 or sv.min() < t0 or sv.max() > t1:
        raise ValueError(f'{grid}: base visits do not bracket all survey observations')
    g0, g1 = a.g_tide_mgal.median(), z.g_tide_mgal.median()
    d['base_model_mgal'] = g0+(g1-g0)*(d.timestamp-t0).dt.total_seconds()/3600/hrs
    d['base_drift_change_mgal'] = d.base_model_mgal-g0
    d['gravity_drift_relative_mgal'] = d.g_tide_mgal-d.base_model_mgal
    usable = d[~d.is_base & d.used]
    counts = d[~d.is_base].groupby(['line','station']).agg(
        n_total=('grav_mgal','size'), any_flag_sd=('flag_sd','any'),
        any_flag_tilt=('flag_tilt','any'), any_flag_reject_fraction=('flag_reject_fraction','any'))
    summary = usable.groupby(['line','station']).agg(
        raw_grav_mgal=('grav_mgal','median'), n_used=('grav_mgal','size'),
        drift_relative_mgal=('gravity_drift_relative_mgal','median'),
        repeat_std_mgal=('gravity_drift_relative_mgal','std'))
    summary = counts.join(summary).reset_index()
    summary['n_used'] = summary.n_used.fillna(0).astype(int)
    return d, summary, dict(open_n=len(a), close_n=len(z), open_range_mgal=float(a.g_tide_mgal.max()-a.g_tide_mgal.min()),
        close_range_mgal=float(z.g_tide_mgal.max()-z.g_tide_mgal.min()), open_median_mgal=g0, close_median_mgal=g1,
        open_time=str(t0), close_time=str(t1), change_mgal=g1-g0, apparent_rate_mgal_hr=(g1-g0)/hrs)


def mapping_table(grid, scheme):
    """Candidate: same CG-5 direction each line, GPS serpentine. Legacy reproduces index alternative."""
    rows = []
    for line in range(1,6):
        shifted = grid == 'grid2' and line == 4
        for raw in (range(11) if shifted else range(1,12)):
            k = raw+int(shifted)
            if scheme == 'candidate' and line % 2 == 0:
                k = 12-k
            if scheme not in ('candidate','legacy'):
                raise ValueError(f'Unknown mapping mode {scheme}')
            rows.append((line,raw,f'{grid}_{(line-1)*11+k}'))
    return pd.DataFrame(rows, columns=['line','station','gps_name'])


def read_gps(path):
    d = pd.read_csv(path).rename(columns={'Name':'gps_name','Longitude':'lon','Latitude':'lat',
                                          'Ellipsoidal height':'gps_ground_m'})
    d = d[d.gps_name.str.fullmatch(r'grid[12]_(?:[0-9]+|base)',na=False)].copy()
    expected = {f'grid{i}_{j}' for i in (1,2) for j in [*range(1,56),'base']}
    if d.gps_name.duplicated().any() or set(d.gps_name) != expected:
        raise ValueError('Expected unique GPS IDs 1–55 and base for both Onyx grids')
    if not np.isfinite(d[['lon','lat','gps_ground_m']].to_numpy(dtype=float)).all():
        raise ValueError('Nonfinite GPS coordinate')
    return d[['gps_name','lon','lat','gps_ground_m','Elevation RMS','Solution status']].reset_index(drop=True)


def dem_masked(dem, window):
    arr = dem.read(1,window=window,boundless=True,masked=True).astype('float64').filled(np.nan)
    return np.where(np.isfinite(arr),arr,np.nan)


def sample_dem(gps, path):
    d = gps.copy()
    with rasterio.open(path) as dem:
        crs = CRS(dem.crs)
        if (not crs.is_projected or any(abs(a.unit_conversion_factor-1)>1e-8 for a in crs.axis_info[:2])
            or dem.transform.b != 0 or dem.transform.d != 0
            or dem.transform.a <= 0 or dem.transform.e >= 0):
            raise ValueError('DEM must be a north-up projected raster with metre XY axes')
        if dem.units[0] not in (None,'m','meter','metre','meters','metres'):
            raise ValueError(f'Convert DEM elevation values to metres first: {dem.units}')
        if dem.scales[0] != 1 or dem.offsets[0] != 0:
            raise ValueError('Apply GeoTIFF band scale and offset explicitly before reduction')
        x,y = Transformer.from_crs(LAT_CRS,crs,always_xy=True).transform(d.lon.to_numpy(),d.lat.to_numpy())
        c,r = (~dem.transform)*(x,y)
        c,r = c-.5,r-.5  # interpolate between pixel centers, not corners
        c0,r0 = np.floor(c).astype(int), np.floor(r).astype(int)
        left, top = int(c0.min()), int(r0.min())
        win = Window(left,top,int(c0.max())-left+2,int(r0.max())-top+2)
        a = dem_masked(dem,win)
        jj,ii = c0-left,r0-top
        u,v = c-c0,r-r0
        z = ((1-u)*(1-v)*a[ii,jj]+u*(1-v)*a[ii,jj+1]+(1-u)*v*a[ii+1,jj]+u*v*a[ii+1,jj+1])
        d['x_m'],d['y_m'],d['dem_z_m'] = x,y,z
        d['gps_minus_dem_m'] = d.gps_ground_m-z
        return d, dict(crs=crs.to_string(), pixel_m=list(dem.res), nodata=str(dem.nodata),
                       band_unit=dem.units[0], raster_shape=[dem.height,dem.width], bounds=list(dem.bounds))


def latitude_gravity_mgal(lat):
    sin2 = np.sin(np.deg2rad(lat))**2
    return 9.7803253359e5*(1+.00193185265241*sin2)/np.sqrt(1-.00669437999013*sin2)


def relief_gz(bounds, surface, x, y, zobs, plane, density):
    """Downward attraction of signed DEM-minus-flat relief, not the full slab."""
    dz = surface-plane
    ok = np.isfinite(dz) & (np.abs(dz)>1e-10)
    if not np.any(ok):
        return 0.
    t = surface[ok]
    p = np.column_stack((bounds[ok], np.minimum(t,plane), np.maximum(t,plane)))
    g = hm.prism_gravity((np.array([x]),np.array([y]),np.array([zobs])),p,
                         density*np.sign(dz[ok]),field='g_z',parallel=False,dtype='float64')[0]
    if not np.isfinite(g):
        raise RuntimeError('Harmonica returned nonfinite g_z; inspect projection, coverage and prism heights.')
    return float(g)


def terrain_tiles(path, d):
    """Read disjoint near-to-far square shells, keeping near pixels unaggregated."""
    tiles, coverage = [], []
    with rasterio.open(path) as dem:
        dx,dy = dem.res
        col,row = (~dem.transform)*((d.x_m.min()+d.x_m.max())/2,(d.y_m.min()+d.y_m.max())/2)
        # Snap to a common block boundary so separately averaged shells do not overlap.
        q = max(BLOCKS)
        col,row = round(col/q)*q,round(row/q)*q
        px = [int(round(w/dx/q))*q for w in RADII]
        py = [int(round(w/dy/q))*q for w in RADII]
        if px[0] < q or py[0] < q or min(np.diff(px)) <= 0 or min(np.diff(py)) <= 0:
            raise ValueError('DEM pixels are too large for these terrain windows')
        for i,(nx,ny,block) in enumerate(zip(px,py,BLOCKS)):
            radial = RADII[i]
            w,e,n,b=col-nx,col+nx,row-ny,row+ny
            if i == 0:
                rects=[(w,e,n,b)]
                xw,yn=dem.transform*(w,n)
                xe,ys=dem.transform*(e,b)
                if not (d.x_m.between(xw,xe).all() and d.y_m.between(ys,yn).all()):
                    raise ValueError('Near terrain window must include all gravity stations and the base')
            else:
                ix,iy=px[i-1],py[i-1]
                rects=[(w,e,n,row-iy),(w,e,row+iy,b),
                       (w,col-ix,row-iy,row+iy),(col+ix,e,row-iy,row+iy)]
            layers={1:[],2:[],4:[]} if i == 0 else {1:[]}
            n_valid = n_total = 0
            for l,r,t,k in rects:
                ar=dem_masked(dem,Window(l,t,r-l,k-t))
                n_valid+=np.isfinite(ar).sum()
                n_total+=ar.size
                for near_factor in layers:
                    bb=near_factor*block
                    z=ar.reshape((k-t)//bb,bb,(r-l)//bb,bb).mean(axis=(1,3))
                    co,ro=np.meshgrid(np.arange(l,r,bb),np.arange(t,k,bb))
                    x,y=dem.transform*(co,ro)
                    layers[near_factor].append((np.column_stack((x.ravel(),x.ravel()+bb*dx,
                                                                 y.ravel()-bb*dy,y.ravel())),z.ravel()))
            coverage.append(dict(nominal_halfwidth_m=radial,actual_halfwidth_x_m=nx*dx,
                                 actual_halfwidth_y_m=ny*dy,native_valid_fraction=float(n_valid/n_total),
                                 block_pixels=block))
            if n_valid != n_total:
                if i == 0:
                    raise ValueError('NoData in near terrain window; use a valid DEM here, do not fill with zero.')
                break
            tiles.append(layers)
    return tiles, coverage


def calculate_terrain(d, base, dem, shift, s):
    points = pd.concat([d,pd.DataFrame([base])],ignore_index=True)
    tiles, coverage = terrain_tiles(dem,points)
    for i, layers in enumerate(tiles):
        tiles[i] = {q:(np.concatenate([x for x,z in layer]),np.concatenate([z for x,z in layer])+shift)
                    for q,layer in layers.items()}
    n = len(tiles)
    def north_up_relief(p, i, factor=1, dz=0):
        xy,z=tiles[i][factor]
        return relief_gz(xy-p[['x_m','x_m','y_m','y_m']].to_numpy(float),
                         z-p.gps_ground_m+dz,0.,0.,p.sensor_above_ground_m,0.,s.density_kgm3)
    modeled=np.array([[north_up_relief(p,i) for i in range(n)] for _,p in points.iterrows()])
    acc=modeled.cumsum(axis=1)
    for i in range(n):
        d[f'terrain_add_{RADII[i]}m_mgal']=-(acc[:-1,i]-acc[-1,i])
    d['terrain_add_mgal']=-(acc[:-1,-1]-acc[-1,-1])
    d['terrain_absolute_add_at_station_mgal']=-acc[:-1,-1]
    for q in (2,4):
        coarse=np.array([north_up_relief(p,0,q) for _,p in points.iterrows()])
        delta=coarse-modeled[:,0]
        d[f'terrain_change_coarse_{q}x_mgal']=-(delta[:-1]-delta[-1])
    for dz,name in ((-.10,'minus'),(.10,'plus')):
        alt=np.array([[north_up_relief(p,i,dz=dz) for i in range(n)] for _,p in points.iterrows()]).sum(axis=1)
        delta=alt-acc[:,-1]
        d[f'terrain_change_shift_{name}10cm_mgal']=-(delta[:-1]-delta[-1])
    return coverage, n, float(-acc[-1,-1])


def abs_max(v):
    return float(np.nanmax(np.abs(v))) if np.isfinite(v).any() else None


def run(files, output, s=Settings(), terrain=True):
    if not np.isfinite(s.density_kgm3) or s.density_kgm3<=0:
        raise ValueError('Density must be positive kg/m³')
    bh=s.sensor_height_m if s.base_sensor_height_m is None else s.base_sensor_height_m
    if not all(np.isfinite(v) and v>=0 for v in (s.sensor_height_m,bh)):
        raise ValueError('Sensor heights must be nonnegative metres above ground')
    if not np.isfinite(s.target_mgal) or s.target_mgal<=0:
        raise ValueError('QC target must be positive mGal')
    out=Path(output)
    out.mkdir(parents=True,exist_ok=True)
    gps=read_gps(files['gps'])
    points, dem_meta = sample_dem(gps,files['dem'])
    report={'settings':asdict(s),'dem':dem_meta,'files':{k:str(v) for k,v in files.items()},'grids':{}}
    if 'audit_dem' in files:
        audit,meta=sample_dem(gps,files['audit_dem'])
        audit.to_csv(out/'alternate_dem_gps_audit.csv',index=False)
        report['alternate_dem']={**meta,'valid_gps_samples':int(audit.dem_z_m.notna().sum()),
                                 'total_gps_samples':len(audit)}
    if points.dem_z_m.isna().any():
        missing=points.loc[points.dem_z_m.isna(),'gps_name'].tolist()
        raise ValueError(f'Working DEM has NoData at {len(missing)} GPS points, e.g. {missing[:5]}. '
                         'For the supplied files use Onyx_Profile_Merged_DEM_UTM13N as dem.')
    if not points['Solution status'].eq('FIX').all():
        raise ValueError('GPS includes a non-FIX solution; review before modelling')
    for grid in ('grid1','grid2'):
        raw,meta=read_cg5(files[grid])
        r,d,drift=reduce_readings(raw,grid,meta,s)
        m=mapping_table(grid,s.mapping)
        if 'map_'+grid in files:
            m=pd.read_csv(files['map_'+grid],usecols=['line','station','gps_name'])
        if set(m.gps_name) != set(points.loc[points.gps_name.str.fullmatch(grid+r'_\d+'),'gps_name']):
            raise ValueError(f'{grid}: station map does not match expected GPS IDs')
        if len(m) != len(d) or set(zip(m.line,m.station)) != set(zip(d.line,d.station)):
            raise ValueError(f'{grid}: station map does not match raw gravity labels')
        d=d.merge(m,on=['line','station'],validate='one_to_one').merge(points,on='gps_name',validate='one_to_one')
        d['mapping_status']='user_supplied' if 'map_'+grid in files else 'provisional_'+s.mapping
        base=points.loc[points.gps_name.eq(grid+'_base')].iloc[0].copy()
        shift=float(d.gps_minus_dem_m.median())  # exclude base from empirical alignment fit
        d['dem_shift_m']=shift
        d['dem_aligned_z_m']=d.dem_z_m+shift
        d['gps_minus_aligned_dem_m']=d.gps_ground_m-d.dem_aligned_z_m
        d['sensor_above_ground_m']=s.sensor_height_m
        base['sensor_above_ground_m']=bh
        d['model_sensor_clearance_m']=d.gps_ground_m+s.sensor_height_m-d.dem_aligned_z_m
        d['relative_ground_height_m']=d.gps_ground_m-base.gps_ground_m
        d['relative_sensor_height_m']=d.relative_ground_height_m+s.sensor_height_m-bh
        d['free_air_add_mgal']=.3086*d.relative_sensor_height_m
        d['latitude_add_mgal']=-(latitude_gravity_mgal(d.lat)-latitude_gravity_mgal(base.lat))
        d['bouguer_slab_subtract_mgal']=2*np.pi*GRAVITATIONAL_CONST*s.density_kgm3*1e5*d.relative_ground_height_m
        d['free_air_relative_mgal']=d.drift_relative_mgal+d.latitude_add_mgal+d.free_air_add_mgal
        d['simple_bouguer_relative_mgal']=d.free_air_relative_mgal-d.bouguer_slab_subtract_mgal
        d['status']='PROVISIONAL'
        info=dict(readings=len(r),base_readings=int(r.is_base.sum()), stations=len(d),metadata=meta,
                  drift=drift,gps_minus_dem_shift_m=shift,
                  gps_dem_residual_rmse_m=float(np.sqrt(np.mean(d.gps_minus_aligned_dem_m**2))),
                  gps_dem_residual_max_m=abs_max(d.gps_minus_aligned_dem_m),
                  base_gps_minus_aligned_dem_m=float(base.gps_minus_dem_m-shift),
                  min_sensor_clearance_m=float(min(d.model_sensor_clearance_m.min(),base.gps_minus_dem_m-shift+bh)),
                  approximate_net_elevation_error_at_dem_rmse_mgal=
                     float(np.sqrt(np.mean(d.gps_minus_aligned_dem_m**2))*abs(.3086-2*np.pi*GRAVITATIONAL_CONST*s.density_kgm3*1e5)))
        if terrain:
            coverage,n,addon=calculate_terrain(d,base,files['dem'],shift,s)
            d['dem_corrected_relative_mgal']=d.simple_bouguer_relative_mgal+d.terrain_add_mgal
            info.update(coverage=coverage,terrain_base_add_mgal=addon,largest_terrain_halfwidth_m=RADII[n-1],
                        terrain_add_min_mgal=float(d.terrain_add_mgal.min()),
                        terrain_add_max_mgal=float(d.terrain_add_mgal.max()),
                        last_shell_max_mgal=abs_max(d[f'terrain_add_{RADII[n-1]}m_mgal']-
                                                 d[f'terrain_add_{RADII[n-2]}m_mgal']) if n>=2 else None)
            for col in d.filter(regex='^terrain_change'):
                info[col+'_absmax']=abs_max(d[col])
            info['terrain_sensitivity_within_target']=bool(n>=2 and
                max(info['last_shell_max_mgal'],*(info[k] for k in info if k.endswith('_absmax')))<s.target_mgal
                and info['min_sensor_clearance_m']>=0)
        d.to_csv(out/f'{grid}_stations.csv',index=False)
        r.to_csv(out/f'{grid}_readings.csv',index=False)
        m.to_csv(out/f'{grid}_station_map.csv',index=False)
        report['grids'][grid]=info
    (out/'qa.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-dir',type=Path,required=True)
    p.add_argument('--output',type=Path,default=Path('results'))
    p.add_argument('--sensor-height',type=float,default=.30)
    p.add_argument('--base-sensor-height',type=float)
    p.add_argument('--density',type=float,default=2670.)
    p.add_argument('--mapping',choices=['candidate','legacy'],default='candidate')
    p.add_argument('--tide-mode',choices=['as_recorded','add_dump','subtract_dump'],default='as_recorded')
    p.add_argument('--grid1-map',type=Path)
    p.add_argument('--grid2-map',type=Path)
    p.add_argument('--dem',type=Path,help='Explicit working DEM override')
    p.add_argument('--reject-flagged',action='store_true')
    p.add_argument('--grid1-open-late-only',action='store_true')
    p.add_argument('--no-terrain',action='store_true')
    a=p.parse_args()
    files=discover(a.data_dir)
    for k, path in [('dem',a.dem),('map_grid1',a.grid1_map),('map_grid2',a.grid2_map)]:
        if path is not None:
            files[k]=path
    cfg=Settings(a.density,a.sensor_height,a.base_sensor_height,a.mapping,a.tide_mode,
                 a.reject_flagged,a.grid1_open_late_only)
    rr=run(files,a.output,cfg,terrain=not a.no_terrain)
    print('PROVISIONAL relative reduction. See', a.output/'qa.json')
    for grid in rr['grids']:
        info=rr['grids'][grid]
        print(f"{grid}: {info['stations']} stations, apparent base change {info['drift']['change_mgal']:+.3f} mGal; "
              f"GPS/DEM residual RMSE {info['gps_dem_residual_rmse_m']:.3f} m")
