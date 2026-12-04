"""Aligned in-plane total magnetic vectors; spatial plots only (V7.1)."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import diagnostics_v7 as dg


def options(p):
    p.add_argument('--plane-y', type=int, default=None, help='XZ cut, global stored y index; default ROI midpoint')
    p.add_argument('--yz-x', nargs='+', type=int, default=[], help='Additional global stored x indices (only if inside ROI)')
    p.add_argument('--yz-offsets', nargs='+', type=int, default=[], help='Additional x-front offsets (cells)')
    p.add_argument('--vector-stride', type=int, default=12, help='Arrow spacing in grid cells')
    p.add_argument('--vector-reference', type=float, default=None, help='Common arrow reference B magnitude in configured units; default plane p95')
    p.add_argument('--head-relative', action='store_true', help='Use x-front rather than global x for XZ horizontal coordinate')
    p.add_argument('--no-component-maps', action='store_true')
    return p


def validate(a):
    if a.vector_stride<1 or (a.vector_reference is not None and (not np.isfinite(a.vector_reference) or a.vector_reference<=0)):
        raise ValueError('positive finite vector stride/reference required')


def plane_data(B, roi, plane, index, front=0, head_relative=False):
    """All scalar arrays are [horizontal,z]; matplotlib takes transpose."""
    x0,x1,y0,y1,z0,z1=roi
    if plane=='xz':
        if not y0<=index<y1: raise ValueError('XZ cut outside ROI')
        i=index-y0; h=np.arange(x0,x1)-(front if head_relative else 0)
        return h,np.arange(z0,z1),B[0,:,i,:],B[2,:,i,:],B[1,:,i,:],i
    if plane=='yz':
        if not x0<=index<x1: raise ValueError('YZ cut outside ROI')
        i=index-x0
        return np.arange(y0,y1),np.arange(z0,z1),B[1,i,:,:],B[2,i,:,:],B[0,i,:,:],i
    raise ValueError(plane)


def extent(h,z):
    return [h[0]-.5,h[-1]+.5,z[0]-.5,z[-1]+.5]


def scalar_slice(a,plane,i):
    return a[:,i,:] if plane=='xz' else a[i,:,:]


def draw(ax,fig,im,h,z,u,v,title,cmap,signed,a,ref,full_h,full_z):
    valid=np.isfinite(im)
    if valid.any():
        vmax=max(float(np.percentile(np.abs(im[valid]),99)),1e-20)
        obj=ax.imshow(np.ma.masked_invalid(im.T),origin='lower',extent=extent(h,z),aspect='equal',interpolation='nearest',cmap=cmap,vmin=-vmax if signed else 0,vmax=vmax)
        fig.colorbar(obj,ax=ax,shrink=.76,pad=.025)
    else:
        ax.text(.5,.5,'No valid scalar data',ha='center',va='center',transform=ax.transAxes)
    stride=a.vector_stride
    # Anchor to the full slice's sampling lattice, even on the trimmed PVI interior.
    ih=np.flatnonzero((h-full_h[0])%stride==0); iz=np.flatnonzero((z-full_z[0])%stride==0)
    if ih.size==0: ih=np.array([len(h)//2])
    if iz.size==0: iz=np.array([len(z)//2])
    xx,zz=np.meshgrid(h[ih],z[iz],indexing='xy')
    uu=u[np.ix_(ih,iz)].T; vv=v[np.ix_(ih,iz)].T
    # Black arrows, light halo for legibility. No unit-vector normalization.
    mask=~np.isfinite(uu)|~np.isfinite(vv)|(np.hypot(uu,vv)==0)
    if (~mask).any() and ref>0:
        q=ax.quiver(xx,zz,np.ma.array(uu,mask=mask),np.ma.array(vv,mask=mask),angles='xy',scale_units='xy',scale=ref/(.72*stride),pivot='mid',color='black',width=.0028,headwidth=3.6,headlength=4.5,minlength=0,zorder=5)
        q.set_path_effects([pe.withStroke(linewidth=.65,foreground='white')])
    ax.set(xlim=extent(full_h,full_z)[:2],ylim=extent(full_h,full_z)[2:],aspect='equal',title=title,ylabel='z (stored cells)')


def plot_maps(path,c,s,d,roi,front,region,j,ep,w,pvi,lag,a):
    """Return metadata for actual cuts. Preserve original V7 statistics untouched."""
    validate(a);path.mkdir(parents=True,exist_ok=True)
    B=d['B']; y=a.plane_y if a.plane_y is not None else roi[2]+j.shape[1]//2
    x=roi[0]+int(np.argmax(j.mean(axis=(1,2),dtype=np.float64)))
    requested=list(dict.fromkeys([x,*a.yz_x,*[front+v for v in a.yz_offsets]]))
    cuts=[('xz',y,'xz')]+[('yz',v,'yz' if v==x else f'yz_x{v:04d}') for v in requested if roi[0]<=v<roi[1]]
    skipped=[v for v in requested if not roi[0]<=v<roi[1]]
    meta={'run':s['run'],'suffix':s['suffix'],'region':region,'front':front,'roi':roi,'field_centering':c['field_centering'],'coordinate_mapping_verified':c.get('verified',{}).get('coordinate_mapping',False),'vector_stride_cells':a.vector_stride,'vector_definition':'total centered B, in-plane components, length proportional to magnitude, no clipping/normalization; per-plane reference unless user supplies common reference','skipped_yz_x_outside_roi':skipped,'cuts':[]}
    if skipped: print(f'{s["suffix"]} {region}: requested YZ cuts outside ROI skipped: {skipped}',flush=True)
    htrim=lag//2
    for plane,index,tag in cuts:
        h,z,u,v,normal,i=plane_data(B,roi,plane,index,front,a.head_relative)
        b=np.sqrt(u*u+v*v+normal*normal); mag=np.hypot(u,v)
        finite=mag[np.isfinite(mag)&(mag>0)]
        ref=a.vector_reference if a.vector_reference is not None else (float(np.percentile(finite,95)) if finite.size else 0.)
        comp=('Bx','Bz','By') if plane=='xz' else ('By','Bz','Bx')
        xlabel=('x - front (stored cells)' if a.head_relative else 'x (stored cells)') if plane=='xz' else 'y (stored cells)'
        fixed='y' if plane=='xz' else 'x'
        title=f'{s["run"]} | nst={s["suffix"]} | {region} | {plane.upper()} at {fixed}={index} (stored index)'
        subtitle=f'Black arrows: ({comp[0]}, {comp[1]}); reference {ref:.3g} B units = {0.72*a.vector_stride:.2g} cells; exploratory'
        panels=[(b,'|B|','viridis',False),(scalar_slice(j,plane,i),'|J|','magma',False),(scalar_slice(ep,plane,i),r'$E_\parallel$','RdBu_r',True),(scalar_slice(w,plane,i),r'$\mathbf{J}\cdot\mathbf{E}$','RdBu_r',True),(None,f'PVI max, lag={lag}','inferno',False),(scalar_slice(d['nej'],plane,i)+scalar_slice(d['npj'],plane,i),'Jet density','viridis',False)]
        fig,axs=plt.subplots(2,3,figsize=(13.5,8),layout='constrained')
        for ax,(im,lab,cmap,signed) in zip(axs.ravel(),panels):
            if im is None:
                if pvi is None or not htrim<=i<j.shape[1 if plane=='xz' else 0]-htrim:
                    ax.text(.5,.5,'PVI unavailable on this cut\n(outside common interior)',ha='center',va='center',transform=ax.transAxes);ax.set_title(lab);ax.set_axis_off();continue
                im=scalar_slice(pvi,plane,i-htrim);sl=slice(htrim,-htrim)
                draw(ax,fig,im,h[sl],z[sl],u[sl,sl],v[sl,sl],lab,cmap,signed,a,ref,h,z)
            else: draw(ax,fig,im,h,z,u,v,lab,cmap,signed,a,ref,h,z)
            ax.set_xlabel(xlabel)
        fig.suptitle(title+'\n'+subtitle,fontsize=12)
        fig.savefig(path/f'maps_{tag}.png',dpi=200);plt.close(fig)
        if not a.no_component_maps:
            fig,axs=plt.subplots(2,3,figsize=(13.5,8),layout='constrained')
            for ax,im,lab,cmap,signed in zip(axs.ravel(),[b,normal,scalar_slice(d['J'][0],plane,i),u,v,scalar_slice(d['E'][0],plane,i)],['|B|',comp[2]+' (normal component)','Jx',comp[0],comp[1],'Ex'],['viridis']+['RdBu_r']*5,[False]+[True]*5):
                draw(ax,fig,im,h,z,u,v,lab,cmap,signed,a,ref,h,z);ax.set_xlabel(xlabel)
            fig.suptitle(title+'\n'+subtitle,fontsize=12);fig.savefig(path/f'magnetic_components_{tag}.png',dpi=200);plt.close(fig)
        meta['cuts'].append(dict(plane=plane,index=int(index),tag=tag,components=list(comp[:2]),reference_B=ref,reference_length_cells=.72*a.vector_stride,coordinate_mode='head_relative' if plane=='xz' and a.head_relative else 'global_stored',pvi_interior=bool(pvi is not None and htrim<=i<j.shape[1 if plane=='xz' else 0]-htrim)))
    (path/'vector_plot_metadata.json').write_text(json.dumps(meta,indent=2))
    return meta
