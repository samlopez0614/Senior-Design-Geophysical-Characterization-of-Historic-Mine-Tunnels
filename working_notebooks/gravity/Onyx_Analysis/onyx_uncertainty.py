"""Uncertainty scenarios for already reduced Onyx data. All analysis gravity in µGal."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
G=6.67430e-11
KEY=['line','station']
OBS='dem_corrected_relative_mgal'
FLAGS=['flag_sd','flag_tilt','flag_reject_fraction']

def config(path=ROOT/'config.json'):
    return json.loads(Path(path).read_text())

def paths(c):
    out=ROOT/c['output_dir']; out.mkdir(parents=True,exist_ok=True)
    return ROOT/c['input_dir'],out

def load(grid,c):
    inp,_=paths(c)
    d=pd.read_csv(inp/f'{grid}_stations.csv').sort_values(KEY).reset_index(drop=True)
    r=pd.read_csv(inp/f'{grid}_readings.csv',parse_dates=['timestamp'])
    qa=json.loads((inp/'qa.json').read_text())
    gps=pd.read_csv(ROOT/c['gps_csv']).set_index('Name')
    if len(d)!=55 or d.duplicated(KEY).any() or d.gps_name.duplicated().any():
        raise ValueError(f'{grid}: expected 55 unique stations / GPS IDs')
    if not np.isfinite(d[['x_m','y_m','gps_ground_m',OBS,'Elevation RMS']]).all().all():
        raise ValueError('Nonfinite station inputs; inspect reduction first')
    r['is_flagged']=r[FLAGS].any(axis=1)
    return d,r,qa,gps

def base_fit(r,sign,mask):
    """Recompute time-dependent base from raw recorded values; sign pertains to exported TIDE."""
    g=r.grav_mgal+sign*r.tide_dump_mgal
    b=r[mask&r.is_base]
    op=b[b.station==0]; cl=b[b.station==1]
    if min(len(op),len(cl))<2: raise ValueError('Need two readings per base visit')
    t0,t1=op.timestamp.median(),cl.timestamp.median()
    f=(r.timestamp-t0).dt.total_seconds()/(t1-t0).total_seconds()
    if not f[~r.is_base].between(0,1).all(): raise ValueError('Unbracketed readings')
    g0,g1=g.loc[op.index].median(),g.loc[cl.index].median()
    return (g-(g0+(g1-g0)*f))*1000,f,op,cl

def station_uncertainty(grid,c):
    d,r,qa,gps=load(grid,c); _,out=paths(c)
    s=qa['settings']; rho=s['density_kgm3']; k=(.3086-2*np.pi*G*rho*1e5)*1000
    sign={'as_recorded':0,'add_dump':1,'subtract_dump':-1}[s['tide_mode']]
    rel,f,op,cl=base_fit(r,sign,r.used)
    idx=pd.MultiIndex.from_frame(d[KEY]); keep=r.used&~r.is_base
    def agg(values,mask=keep,method='median'):
        return getattr(r.assign(v=values).loc[mask].groupby(KEY).v,method)().reindex(idx).to_numpy()
    med=agg(rel)
    if not np.allclose(med,d.drift_relative_mgal*1000,atol=1e-5,rtol=0):
        raise ValueError('Saved reading and station tables do not match current QA settings')
    d['observed_ugal']=d[OBS]*1000
    d['repeat_sd_ugal']=agg(rel,method='std')
    d['mean_minus_median_ugal']=agg(rel,method='mean')-med
    d['unflagged_minus_original_ugal']=agg(rel,keep&~r.is_flagged)-med
    d['flagged_fraction']=agg(r.is_flagged.astype(float),method='mean')
    d['n_unflagged']=r.loc[keep&~r.is_flagged].groupby(KEY).size().reindex(idx,fill_value=0).to_numpy()
    d['instrument_median_sd_ugal']=agg(r.sd_mgal*1000)
    d['field_note']=''
    if grid=='grid2':
        for line,station,note in [(1,4,'bush'),(3,1,'poor leveling'),(4,0,'label 0 is actual station 1; mapping retained')]:
            d.loc[(d.line==line)&(d.station==station),'field_note']=note
    d['field_quality_flag']=d.field_note.isin(['bush','poor leveling'])
    d['qc_flag']=(d.flagged_fraction>0)|d.field_quality_flag|(d.repeat_sd_ugal>=c['exclude_repeat_sd_ugal'])
    # Not an estimated standard error unless independent repeats are supported.
    n_eff=np.minimum(d.n_used,c['effective_repeat_n'])
    if (n_eff<=0).any(): raise ValueError('Station has no usable readings')
    rep=d.repeat_sd_ugal.fillna(c['exclude_repeat_sd_ugal'])/np.sqrt(n_eff)
    d['repeat_proxy_ugal']=np.maximum(rep,c['random_floor_ugal'])
    d['gps_precision_proxy_ugal']=abs(k)*d['Elevation RMS']
    d['sensor_height_proxy_ugal']=308.6*c['station_sensor_height_sigma_m']
    d['local_sigma_proxy_ugal']=np.sqrt(d.repeat_proxy_ugal**2+d.gps_precision_proxy_ugal**2+d.sensor_height_proxy_ugal**2)
    d['weight_sigma_ugal']=d.local_sigma_proxy_ugal*np.where(d.qc_flag,c['flag_weight_sigma_multiplier'],1.)
    d['relative_weight']=1/d.weight_sigma_ugal**2
    d['relative_weight']/=d.relative_weight.max()
    d['exclude_comparison']=(d.n_unflagged==0)|(d.repeat_sd_ugal>=c['exclude_repeat_sd_ugal'])|d.field_quality_flag
    d['exclude_reason']=np.select([d.n_unflagged==0,d.repeat_sd_ugal>=c['exclude_repeat_sd_ugal'],d.field_quality_flag],['all used readings flagged','high repeat SD','field note'],default='')
    t=agg(f)
    vectors={}
    for alt in [-1,0,1]:
        if alt!=sign: vectors[f'tide_sign_{alt}']=agg(base_fit(r,alt,r.used)[0])-med
    for name,visit,factor in [('opening_base',op,1-t),('closing_base',cl,t)]:
        # full repeat SD conservatively, not an independently calibrated base uncertainty
        vectors[name]=factor*max(visit.g_tide_mgal.std()*1000,c['random_floor_ugal'])
    vectors['curved_drift']=4*t*(1-t)*c['curved_drift_midpoint_ugal']
    vectors['base_gps']=np.full(len(d),abs(k)*float(gps.loc[grid+'_base','Elevation RMS']))
    vectors['base_sensor']=np.full(len(d),308.6*c['base_sensor_height_sigma_m'])
    for alt in c['density_range_kgm3']:
        vectors[f'density_{alt}']=(d.terrain_add_mgal-d.bouguer_slab_subtract_mgal)*1000*(alt/rho-1)
    for col in d.filter(regex='^terrain_change'):
        vectors[col]=d[col].to_numpy()*1000*c['terrain_sensitivity_scale']
    shells=sorted([x for x in d if x.startswith('terrain_add_') and x.endswith('m_mgal')],key=lambda x:int(x.split('_')[2][:-1]))
    vectors['outer_shell']=(d[shells[-1]]-d[shells[-2]])*1000
    v=pd.DataFrame(vectors)
    # save separate scenarios, not falsely independent Gaussian errors.
    for prefix in ['tide','density','terrain_change']:
        d[prefix+'_max_abs_ugal']=v.filter(regex='^'+prefix).abs().max(axis=1)
    d['scenario_max_abs_ugal']=v.abs().max(axis=1)
    # illustrative correlated covariance for synthetic stress tests only: one largest-norm
    # direction for mutually exclusive alternatives; equal one-sigma scales are assumed.
    dirs=[]
    for prefix in ['tide','density','terrain_change_coarse','terrain_change_shift']:
        q=v.filter(regex='^'+prefix)
        if not q.empty: dirs.append(q.loc[:,(q**2).sum().idxmax()].to_numpy())
    for name in ['opening_base','closing_base','curved_drift','base_gps','base_sensor','outer_shell']:
        dirs.append(v[name].to_numpy())
    # weight proxy includes explicit risk inflation, not calibrated noise
    C=np.diag(d.weight_sigma_ugal.to_numpy()**2)
    for q in dirs: C+=np.outer(q,q)
    d['stress_sigma_proxy_ugal']=np.sqrt(np.diag(C))
    d.to_csv(out/f'{grid}_station_uncertainty.csv',index=False)
    pd.concat([d[KEY],v],axis=1).to_csv(out/f'{grid}_correlated_scenarios.csv',index=False)
    np.save(out/f'{grid}_stress_covariance_ugal2.npy',C)
    # preserve every reading; per-reading proxy uses station scatter, not instrument SD as SE
    readings=r.merge(d[KEY+['observed_ugal','weight_sigma_ugal','repeat_proxy_ugal','gps_precision_proxy_ugal','sensor_height_proxy_ugal','qc_flag','field_note']],on=KEY,how='left',validate='many_to_one')
    readings['reading_relative_ugal']=readings.source_row.map(dict(zip(r.source_row,rel)))
    readings['reading_local_proxy_ugal']=np.sqrt(readings.repeat_proxy_ugal**2+readings.gps_precision_proxy_ugal**2+readings.sensor_height_proxy_ugal**2)
    readings['reading_minus_station_median_ugal']=readings.reading_relative_ugal-readings.set_index(KEY).index.map(dict(zip(idx,med))).to_numpy(dtype=float)
    readings.loc[readings.is_base,'reading_local_proxy_ugal']=np.where(readings.loc[readings.is_base,'station']==0,max(op.g_tide_mgal.std()*1000,c['random_floor_ugal']),max(cl.g_tide_mgal.std()*1000,c['random_floor_ugal']))
    readings.to_csv(out/f'{grid}_reading_uncertainty.csv',index=False)
    return d,v,C
