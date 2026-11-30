"""Run from any directory: python run_analysis.py [--raw] [--config path]."""
import argparse
from pathlib import Path
from onyx_uncertainty import ROOT,config
from onyx_interpolate import comparison
from onyx_forward import compare
def raw_reduce(c):
    from onyx_reduce import run,discover,Settings
    import json
    files=discover(ROOT/'data')
    # Explicitly preserve previously supplied station joins.
    for g in ['grid1','grid2']: files['map_'+g]=ROOT/'baseline'/f'{g}_station_map.csv'
    settings=Settings(**json.loads((ROOT/'baseline/qa.json').read_text())['settings'])
    run(files,ROOT/'reduced_from_raw',settings)
    c['input_dir']='reduced_from_raw'
    return c
def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--raw',action='store_true'); p.add_argument('--config',type=Path,default=ROOT/'config.json'); a=p.parse_args()
    c=config(a.config)
    if a.raw: c=raw_reduce(c)
    for g in ['grid1','grid2']:
        print(g,comparison(g,c).to_string(index=False))
        print(compare(g,c)[2])
if __name__=='__main__': main()
