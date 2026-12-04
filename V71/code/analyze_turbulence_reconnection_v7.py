#!/usr/bin/env python3
"""V7 independent spatial survey: matched moving box and adaptive head window."""
import argparse,csv,json,gc,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pic_io_v7 as io
import diagnostics_v7 as dg
import vector_maps_v71 as vm

BINS=[0,1,2,3,4,6,np.inf]
def table(path,rows):
    if not rows: return
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)
def dump(path,d): Path(path).write_text(json.dumps(d,indent=2,allow_nan=False))
def save(fig,path): fig.savefig(path,dpi=170,bbox_inches='tight');plt.close(fig)
def maps(path,c,s,d,roi,front,region,j,ep,w,pvi,interior,lag,sites,lines,a):
    vm.plot_maps(path,c,s,d,roi,front,region,j,ep,w,pvi,lag,a)
    fig=plt.figure(figsize=(8,6)); ax=fig.add_subplot(projection='3d')
    if sites:
        v=np.asarray([[s['x']-front,s['y'],s['z'],s['work_sum']] for s in sites]);lim=max(np.percentile(abs(v[:,3]),95),1e-20);sc=ax.scatter(v[:,0],v[:,1],v[:,2],c=v[:,3],cmap='RdBu_r',vmin=-lim,vmax=lim,s=8);fig.colorbar(sc,ax=ax,label='Candidate signed work (cell sum)')
    for line in lines: ax.plot(line[:,0]-front,line[:,1],line[:,2],lw=.7,color='black',alpha=.6)
    ax.set(xlabel='x - front (cells)',ylabel='y',zlabel='z',title='Candidate peaks and instantaneous sampled field lines');ax.set_xlim(roi[0]-front,roi[1]-1-front);ax.set_ylim(roi[2],roi[3]-1);ax.set_zlim(roi[4],roi[5]-1);save(fig,path/'candidate_topology_3d.png')

def survey(c,s,d,roi,front,region,a,path):
    path.mkdir(parents=True);dx=c['dx']; B=d['B'];j,ep,w,b=dg.fields(c,d);mask,sites,threshold=dg.candidates(c,d,roi,j,ep,w)
    table(path/'candidate_sites.csv',sites or [dict(site='',cells=0)])
    # Common center mask at each lag; binned means use equal cell volumes.
    sf=dg.structure(dg.fluct(B,a.detrend),a.lags,dx);table(path/'structure_functions.csv',sf)
    if region=='fixed' or a.adaptive_spectra:
        shells,dirs,fft=dg.spectrum(dg.fluct(B,a.detrend),dx,a.window);table(path/'magnetic_spectrum.csv',shells);table(path/'directional_spectrum.csv',dirs);dump(path/'spectrum_meta.json',fft)
    conditional=[]; stratified=[]; primary=None
    for lag in a.pvi_lags:
        if lag>=min(b.shape): continue
        pv,sl,rms=dg.pvi_max(B,lag); rows=dg.conditional(pv,j[sl],ep[sl],w[sl],mask[sl],BINS)
        conditional.extend(dict(lag=lag,ell=lag*dx,rms_x=rms[0],rms_y=rms[1],rms_z=rms[2],**r) for r in rows)
        if lag==a.map_lag:
            primary=(pv,sl)
            xi=np.arange(roi[0]+lag//2,roi[1]-lag//2)-front
            for lo in range(int(np.floor(xi[0]/50)*50),int(xi[-1])+1,50):
                z=(xi>=lo)&(xi<lo+50)
                if z.any():
                    rr=dg.conditional(pv[z],j[sl][z],ep[sl][z],w[sl][z],mask[sl][z],BINS)
                    stratified.extend(dict(xi_low=lo,xi_high=lo+50,lag=lag,**v) for v in rr)
        else: del pv
    table(path/'conditional_pvi.csv',conditional);table(path/'conditional_pvi_axial_bands.csv',stratified)
    # Profiles locate structures in head-relative coordinates.
    fields={'B_energy':.5*c['field_energy_factor']*b*b,'E_energy':.5*c['field_energy_factor']*dg.dot(d['E'],d['E']),'Jmag':j,'JE':w,'candidate':mask,'jet_density':d['nej']+d['npj']}
    profiles={k:v.mean(axis=(1,2),dtype=np.float64) for k,v in fields.items()}; profiles['abs_Epar']=np.divide(np.nansum(abs(ep),axis=(1,2),dtype=np.float64),np.isfinite(ep).sum(axis=(1,2)),out=np.full(b.shape[0],np.nan),where=np.isfinite(ep).sum(axis=(1,2))>0)
    table(path/'head_profiles.csv',[dict(x=roi[0]+i,xi=roi[0]+i-front,**{k:float(v[i]) if np.isfinite(v[i]) else None for k,v in profiles.items()}) for i in range(b.shape[0])])
    seeds=[];origin=np.asarray(roi[::2]);selected=sorted(sites,key=lambda r:r['peak_J'],reverse=True)[:a.trace_sites]
    for site in selected:
        p=np.asarray([site[k] for k in 'xyz'])-origin
        # Center seed plus neighboring seeds, to show local static mapping.
        for k,delta in enumerate(([0,0,0],[0,1,0],[0,0,1])):
            seed=p+delta
            if np.all(seed>=0) and np.all(seed<np.asarray(b.shape)): seeds.append((f"{site['site']}_{k}",seed))
    lines=[];line_rows=[];points=[]
    for sid,line,ee,vol,stop in (dg.line_samples(B,d['E'],seeds,dx,c['B_floor'],a.trace_steps) if seeds else []):
        line=line+origin;lines.append(line);line_rows.append(dict(seed=sid,points=len(line),sampled_voltage=vol,stop_minus=stop[0],stop_plus=stop[1],**{f'{end}_{k}':float(v) for end,pos in [('start',line[0]),('end',line[-1])] for k,v in zip('xyz',pos)}))
        points.extend(dict(seed=sid,point=i,x=float(p[0]),y=float(p[1]),z=float(p[2]),Eparallel=float(ee[i]) if np.isfinite(ee[i]) else None) for i,p in enumerate(line))
    table(path/'sampled_field_lines.csv',line_rows);table(path/'field_line_points.csv',points)
    if primary is not None and not a.no_maps: maps(path,c,s,d,roi,front,region,j,ep,w,*primary,a.map_lag,sites,lines,a)
    pos=np.maximum(w,0);totalpos=pos.sum(dtype=np.float64);part=pos[mask].sum(dtype=np.float64);vf=dg.mean(mask); valid=np.isfinite(ep)
    m=dict(run=s['run'],suffix=s['suffix'],time=s['time'],region=region,front=front,**{k:v for k,v in zip(('x0','x1_exclusive','y0','y1_exclusive','z0','z1_exclusive'),roi)},cells=b.size,cell_sum_volume=b.size*dx**3,mean_uB=dg.mean(fields['B_energy']),mean_uE=dg.mean(fields['E_energy']),mean_JE=dg.mean(w),mean_J=dg.mean(j),Eparallel_rms=float(np.sqrt(dg.mean(ep[valid]**2))) if valid.any() else None,Eparallel_valid_fraction=dg.mean(valid),candidate_count=len(sites),candidate_fraction=vf,candidate_positive_work_fraction=float(part/totalpos) if totalpos else None,candidate_positive_work_enrichment=float(part/totalpos/vf) if totalpos and vf else None,candidate_net_work=float(w[mask].sum(dtype=np.float64)*dx**3),current_threshold=threshold,current_threshold_mode='percentile' if c.get('current_threshold') is None else 'absolute',**{f'mean_JE_{k}':dg.mean(dg.dot(d['J'+k],d['E'])) for k in io.POP},detrend=a.detrend,exploratory=a.exploratory)
    dump(path/'metrics.json',m);return m

def overview(out,rows):
    fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for run,region in sorted({(r['run'],r['region']) for r in rows}):
        rr=sorted([r for r in rows if r['run']==run and r['region']==region],key=lambda r:r['time']);t=[r['time'] for r in rr];label=f'{run} {region}'
        for ax,k,title in zip(axs.ravel(),['mean_uB','mean_uE','candidate_fraction','mean_JE'],['Magnetic energy density','Electric energy density','Candidate cell fraction','Signed electromagnetic work density']):
            ax.plot(t,[r[k] for r in rr],'-o',ms=3,label=label);ax.set(xlabel='Configured time label',ylabel=title)
    axs[0,0].legend(fontsize=7);save(fig,out/'temporal_overview.png')
    for run,region in sorted({(r['run'],r['region']) for r in rows}):
        rr=sorted([r for r in rows if r['run']==run and r['region']==region],key=lambda r:r['time']);fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
        for r in rr:
            p=out/region/run/r['suffix'];label=r['suffix'];
            def read(name):
                f=p/name
                if not f.exists(): return []
                with f.open() as stream: return list(csv.DictReader(stream))
            sp=read('magnetic_spectrum.csv');sp=[v for v in sp if float(v['k_low'])>0 and float(v['power_per_k'])>0]
            if sp: axs[0,0].loglog([float(v['k']) for v in sp],[float(v['power_per_k']) for v in sp],label=label)
            sf=[v for v in read('structure_functions.csv') if v['axis']=='y' and v['flatness']];
            if sf: axs[0,1].loglog([float(v['ell']) for v in sf],[float(v['flatness']) for v in sf],'-o',ms=2,label=label)
            co=read('conditional_pvi.csv');co=[v for v in co if int(v['lag'])==min(int(q['lag']) for q in co) and v['mean_JE']];
            for ax,key in zip(axs[1],['mean_JE','mean_J']):
                if co: ax.plot([float(v['PVI_low']) for v in co],[float(v[key]) for v in co],'-o',ms=3,label=label)
        for ax,(x,y) in zip(axs.ravel(),[('k (configured units)','Shell power / dk'),('lag (configured units)','Transverse y flatness'),('PVI bin lower edge','Conditional signed J dot E'),('PVI bin lower edge','Conditional |J|')]):
            ax.set(xlabel=x,ylabel=y)
            if ax.lines: ax.legend(fontsize=6,ncol=2)
        fig.suptitle(f'{run}: {region} region; PVI=max of directional centered increments');save(fig,out/f'{run}_{region}_statistics.png')

def parser():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('config',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--exploratory',action='store_true');p.add_argument('--region',choices=['fixed','adaptive','both'],default='both');p.add_argument('--snapshots',nargs='+');p.add_argument('--injector',type=int,default=100);p.add_argument('--advance',type=int,default=100);p.add_argument('--behind',type=int,default=100);p.add_argument('--ahead',type=int,default=50);p.add_argument('--behind-growth',type=int,default=25);p.add_argument('--transverse',nargs=4,type=int,default=[231,531,231,531]);p.add_argument('--front-mode',choices=['nominal','density'],default='nominal');p.add_argument('--front-threshold',type=float,default=.1);p.add_argument('--front-min-planes',type=int,default=3);p.add_argument('--front-search-max',type=int,default=None);p.add_argument('--detrend',choices=['axial_mean','plane_mean','global_mean','raw'],default='axial_mean');p.add_argument('--window',choices=['hann','none'],default='hann');p.add_argument('--lags',nargs='+',type=int,default=[1,2,4,8,10,16,32]);p.add_argument('--pvi-lags',nargs='+',type=int,default=[2,10,20]);p.add_argument('--map-lag',type=int,default=10);p.add_argument('--trace-sites',type=int,default=8);p.add_argument('--trace-steps',type=int,default=120);p.add_argument('--adaptive-spectra',action='store_true');p.add_argument('--no-maps',action='store_true');p.add_argument('--max-cells',type=int,default=40_000_000);return vm.options(p)

def main(argv=None):
    a=parser().parse_args(argv);c=json.loads(a.config.read_text());io.validate(c,a.exploratory);vm.validate(a)
    if min(a.behind,a.ahead,a.advance)<1 or a.behind_growth<0 or min(a.lags)<1 or any(v<2 or v%2 for v in a.pvi_lags) or a.map_lag not in a.pvi_lags or a.trace_sites<0 or a.trace_steps<1: raise ValueError('invalid geometry, lag, or tracing options')
    snaps=[s for s in c['snapshots'] if not a.snapshots or s['suffix'] in a.snapshots];
    if not snaps or (a.snapshots and set(a.snapshots)-{s['suffix'] for s in snaps}): raise ValueError('snapshot selection missing')
    if len({(s['run'],s['suffix']) for s in snaps})!=len(snaps): raise ValueError('duplicate snapshots')
    a.out.mkdir(parents=True,exist_ok=False);dump(a.out/'settings.json',dict(config=c,arguments={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},notice='Static spatial samples; no reconnection-rate or particle kinetic-energy claim. Cell-sum quadrature.'))
    rows=[]
    for s in snaps:
        nst=int(s['suffix']);nom=a.injector+a.advance*nst;front=nom
        if a.front_mode=='density': front=io.measure_front(c,s,[a.injector,a.front_search_max or c['stored_shape'][0],*a.transverse],a.front_threshold,a.front_min_planes)
        regs=io.regions(front,nst,a.behind,a.ahead,a.behind_growth,a.transverse,c['stored_shape']);keys=['fixed','adaptive'] if a.region=='both' else [a.region];outer=regs['adaptive'] if 'adaptive' in keys else regs['fixed'];cells=int(np.prod(np.diff(np.asarray(outer).reshape(3,2),axis=1)))
        if cells>a.max_cells: raise ValueError(f'{cells} cells exceed --max-cells; adjust geometry or consciously raise limit')
        print(f"Processing {s['run']} {s['suffix']} front={front} regions={keys} outer={outer}",flush=True);d=io.load(c,s,outer)
        for region in keys:
            roi=regs[region];r=survey(c,s,io.subset(d,outer,roi),roi,front,region,a,a.out/region/s['run']/s['suffix']);r['front_nominal']=nom;rows.append(r);table(a.out/'time_metrics_v7.csv',rows)
        del d;gc.collect()
    overview(a.out,rows);print('Complete',a.out,flush=True)
if __name__=='__main__': main()
