from pathlib import Path
import json
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
G=6.67430e-11
KEY=['line','station']
def audit(root=ROOT, target=.010):
    root=Path(root); out=root/'audit_results'; out.mkdir(exist_ok=True)
    qa=json.loads((root/'previous/qa.json').read_text()); s=qa['settings']; rho=s['density_kgm3']; rows=[]
    gps=pd.read_csv(next((root/'data').glob('onyx*.csv'))).set_index('Name')
    def check(grid,name,error,tol):
        a=np.asarray(error,dtype=float); m=float(np.max(np.abs(a))) if a.size and np.isfinite(a).all() else np.inf
        rows.append(dict(grid=grid,check=name,status='PASS' if m<=tol else 'FAIL',max_error=m,tolerance=tol))
    def review(grid,name): rows.append(dict(grid=grid,check=name,status='REVIEW',max_error=np.nan,tolerance=np.nan))
    for grid,stem in [('grid1','T095927'),('grid2','T095903')]:
        d=pd.read_csv(root/f'previous/{grid}_stations.csv'); r=pd.read_csv(root/f'previous/{grid}_readings.csv'); b=gps.loc[grid+'_base']; meta=qa['grids'][grid]['metadata']
        raw=[]
        for i,line in enumerate(next((root/'data').glob(stem+'*.TXT')).read_text().splitlines(),1):
            if line.strip() and not line.lstrip().startswith('/'):
                v=line.split(); raw.append([i,float(v[0]),float(v[1]),float(v[3]),float(v[8]),v[11],v[14]])
        a=pd.DataFrame(raw,columns=['source_row','line','station','grav','tide','time','date']).merge(r,on='source_row',validate='one_to_one',suffixes=('_raw',''))
        check(grid,'raw row coverage',len(raw)-len(a),0); check(grid,'saved row coverage',len(r)-len(a),0)
        for x,y in [('line_raw','line'),('station_raw','station'),('grav','grav_mgal'),('tide','tide_dump_mgal')]: check(grid,'raw '+x,a[x]-a[y],1e-9)
        t=pd.to_datetime(a.date_raw+' '+a.time_raw); check(grid,'timestamps',(t-pd.to_datetime(a.timestamp)).dt.total_seconds(),0)
        def drift(tide_sign=0, late=False, flagged=False):
            g=a.grav+tide_sign*a.tide; used=a.used.copy()
            if late and grid=='grid1': used &= ~((a.line==0)&(a.station==0)&(a.time_raw<'10:48:00'))
            if flagged: used &= ~a[['flag_sd','flag_tilt','flag_reject_fraction']].any(axis=1)
            op=used&(a.line==0)&(a.station==0); cl=used&(a.line==0)&(a.station==1)
            f=(t-t[op].median()).dt.total_seconds()/(t[cl].median()-t[op].median()).total_seconds(); model=g[op].median()+(g[cl].median()-g[op].median())*f
            rel=g-model; med=a.assign(rel=rel).loc[used&(a.line!=0)].groupby(KEY).rel.median(); return rel,med,model
        sign={'as_recorded':0,'add_dump':1,'subtract_dump':-1}[s['tide_mode']]; rel,med,model=drift(sign)
        check(grid,'drift reading arithmetic',rel-a.gravity_drift_relative_mgal,1e-8)
        idx=pd.MultiIndex.from_frame(d[KEY]); check(grid,'station median',med.reindex(idx).values-d.drift_relative_mgal,1e-8)
        for label,sg,late,flag in [('tide plus',1,False,False),('tide minus',-1,False,False),('late base',sign,True,False),('flag exclusion',sign,False,True)]:
            _,alt,_=drift(sg,late,flag); delta=alt.reindex(idx).values-med.reindex(idx).values; d[label+'_delta_mgal']=delta; check(grid,label+' sensitivity',delta,target)
        p=gps.loc[d.gps_name]; h=p['Ellipsoidal height'].values-b['Ellipsoidal height']; bh=s['base_sensor_height_m']; bh=s['sensor_height_m'] if bh is None else bh
        fa=.3086*(h+s['sensor_height_m']-bh); slab=2*np.pi*G*rho*1e5*h
        def normal(lat):
            q=np.sin(np.radians(lat))**2; return 978032.53359*(1+.00193185265241*q)/np.sqrt(1-.00669437999013*q)
        lat=normal(b.Latitude)-normal(p.Latitude.values)
        for name,calc in [('gps_ground_m',p['Ellipsoidal height'].values),('free_air_add_mgal',fa),('bouguer_slab_subtract_mgal',slab),('latitude_add_mgal',lat),('simple_bouguer_relative_mgal',med.reindex(idx).values+fa+lat-slab),('dem_corrected_relative_mgal',d.simple_bouguer_relative_mgal+d.terrain_add_mgal)]: check(grid,name,calc-d[name],1e-7)
        with rasterio.open(next((root/'data').glob('*.tif'))) as ds:
            x,y=Transformer.from_crs(4326,ds.crs,always_xy=True).transform(p.Longitude.values,p.Latitude.values); check(grid,'projected x',x-d.x_m,1e-5); check(grid,'projected y',y-d.y_m,1e-5)
            arr=ds.read(1,masked=True).astype(float).filled(np.nan); c,rr=(~ds.transform)*(x,y); c-=.5; rr-=.5; j=np.floor(c).astype(int); i=np.floor(rr).astype(int); u=c-j; v=rr-i; z=arr[i,j]*(1-u)*(1-v)+arr[i,j+1]*u*(1-v)+arr[i+1,j]*(1-u)*v+arr[i+1,j+1]*u*v
            check(grid,'DEM bilinear sampling',z-d.dem_z_m,1e-6); check(grid,'DEM median shift',np.median(p['Ellipsoidal height'].values-z)-d.dem_shift_m,1e-6)
        info=qa['grids'][grid]; check(grid,'terrain base subtraction',d.terrain_absolute_add_at_station_mgal-info['terrain_base_add_mgal']-d.terrain_add_mgal,1e-8)
        for col in d.filter(regex='^terrain_change'): check(grid,col,d[col],target)
        cols=[c for c in d if c.startswith('terrain_add_') and c!='terrain_add_mgal']; check(grid,'outer shell increment',d[cols[-1]]-d[cols[-2]],target)
        check(grid,'density sensitivity 2200 vs 2670',(d.terrain_add_mgal-d.bouguer_slab_subtract_mgal)*(2200/rho-1),target)
        for item in ['field mapping and base identity','tide convention: '+str(meta.get('Tide Correction','UNKNOWN')),'linear drift validity (two visits only)','vertical datum and antenna height','actual sensor heights','host density and DEM accuracy','independent terrain kernel and coverage verification']: review(grid,item)
        d.to_csv(out/f'{grid}_diagnostics.csv',index=False)
        fig,ax=plt.subplots(1,2,figsize=(11,4)); ax[0].plot(t,a.grav-model,'.',ms=2); ax[0].set_ylabel('Relative gravity (mGal)'); ax[0].tick_params(axis='x',rotation=25); ax[1].scatter(d.x_m-d.x_m.mean(),d.y_m-d.y_m.mean(),c=d.terrain_add_mgal); ax[1].set_title('Terrain correction (mGal)'); ax[1].set_aspect('equal'); fig.tight_layout(); fig.savefig(out/f'{grid}_qc.png',dpi=160); plt.close(fig)
    report=pd.DataFrame(rows); report.to_csv(out/'checks.csv',index=False); return report
if __name__=='__main__': print(audit().to_string(index=False))
