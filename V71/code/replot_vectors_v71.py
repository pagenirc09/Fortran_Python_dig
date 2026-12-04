#!/usr/bin/env python3
"""Regenerate V7 spatial figures from original production files and recorded ROI.
Does not recalculate spectra, candidates or alter original results."
"""
import argparse,csv,json,gc
from pathlib import Path
import pic_io_v7 as io
import diagnostics_v7 as dg
import vector_maps_v71 as vm


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--snapshots',nargs='+');p.add_argument('--region',choices=['both','fixed','adaptive'],default='both');p.add_argument('--max-cells',type=int,default=40_000_000);vm.options(p);a=p.parse_args(argv);vm.validate(a)
    settings=json.loads((a.results/'settings.json').read_text());c=settings['config'];args=settings['arguments'];lag=int(args['map_lag']);io.validate(c,bool(args.get('exploratory',False)))
    with (a.results/'time_metrics_v7.csv').open() as f: rows=list(csv.DictReader(f))
    if a.snapshots and set(a.snapshots)-{r['suffix'] for r in rows}: raise ValueError('requested snapshot missing from original results')
    rows=[r for r in rows if (not a.snapshots or r['suffix'] in a.snapshots) and (a.region=='both' or r['region']==a.region)]
    if not rows: raise ValueError('no matching original rows')
    snaps={(s['run'],s['suffix']):s for s in c['snapshots']};groups={}
    for r in rows: groups.setdefault((r['run'],r['suffix']),[]).append(r)
    a.out.mkdir(parents=True,exist_ok=False)
    for key,rr in groups.items():
        s=snaps[key]; pairs=[(r,[int(r[k]) for k in ('x0','x1_exclusive','y0','y1_exclusive','z0','z1_exclusive')]) for r in rr]
        outer=[(min if i%2==0 else max)(roi[i] for _,roi in pairs) for i in range(6)]
        cells=(outer[1]-outer[0])*(outer[3]-outer[2])*(outer[5]-outer[4]);
        if cells>a.max_cells: raise ValueError('original ROI exceeds safety limit')
        print(f'Plotting {key} outer={outer}',flush=True);d=io.load(c,s,outer)
        for r,roi in pairs:
            data=io.subset(d,outer,roi);j,ep,w,b=dg.fields(c,data);del b
            pvi,_,_=dg.pvi_max(data['B'],lag) if lag<min(j.shape) else (None,None,None)
            vm.plot_maps(a.out/r['region']/r['run']/r['suffix'],c,s,data,roi,int(r['front']),r['region'],j,ep,w,pvi,lag,a)
            del data,j,ep,w,pvi
        del d;gc.collect()
    print('Complete',a.out,flush=True)
if __name__=='__main__':main()
