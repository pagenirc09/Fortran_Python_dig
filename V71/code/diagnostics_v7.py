"""Spatial, simulation-frame diagnostics. No causal reconnection classifier."""
import numpy as np
from scipy import fft, ndimage as ndi
from scipy.interpolate import RegularGridInterpolator

AX='xyz'
def dot(a,b): return np.einsum('i...,i...->...',a,b)
def norm(a): return np.sqrt(dot(a,a))
def mean(a): return float(np.mean(a,dtype=np.float64))
def fluct(B,mode):
    if mode=='axial_mean': return B-B.mean(axis=1,keepdims=True,dtype=np.float64).astype(np.float32)
    if mode=='plane_mean': return B-B.mean(axis=(2,3),keepdims=True,dtype=np.float64).astype(np.float32)
    if mode=='global_mean': return B-B.mean(axis=(1,2,3),keepdims=True,dtype=np.float64).astype(np.float32)
    if mode=='raw': return B
    raise ValueError(mode)

def spectrum(B,dx,window='hann'):
    """Shell bin integrated fluctuation power per dk; rFFT Hermitian weights.
    Directional spectra fold +/- k. Window power corrected; not deconvolved.
    """
    shape=B.shape[1:]; N=np.prod(shape,dtype=np.int64)
    w=[np.hanning(n).astype('f4') if window=='hann' else np.ones(n,'f4') for n in shape]
    w2=np.prod([mean(a*a) for a in w]); p=np.zeros((shape[0],shape[1],shape[2]//2+1),'f4')
    expected=0.
    for b in B:
        a=b*w[0][:,None,None]*w[1][None,:,None]*w[2][None,None,:]
        expected+=mean(a*a)/w2
        f=fft.rfftn(a,workers=1); p+=f.real**2+f.imag**2
    p/=float(N)**2*w2
    p[:,:,1:-1 if shape[2]%2==0 else None]*=2
    ks=[2*np.pi*fft.fftfreq(n,dx) for n in shape[:2]]+[2*np.pi*fft.rfftfreq(shape[2],dx)]
    dk=2*np.pi/(max(shape)*dx)
    k=np.sqrt(ks[0][:,None,None]**2+ks[1][None,:,None]**2+ks[2][None,None,:]**2)
    idx=np.floor(k/dk+1e-10).astype(np.int32); shell=np.bincount(idx.ravel(),weights=p.ravel()); count=np.bincount(idx.ravel()); del idx,k
    rows=[dict(k_low=i*dk,k_high=(i+1)*dk,k=(i+.5)*dk,power=float(v),power_per_k=float(v/dk),stored_modes=int(count[i])) for i,v in enumerate(shell)]
    directional=[]
    for axis in range(3):
        v=p.sum(axis=tuple(j for j in range(3) if j!=axis),dtype=np.float64); dk1=2*np.pi/(shape[axis]*dx)
        ids=np.rint(np.abs(ks[axis])/dk1).astype(int); v=np.bincount(ids,weights=v)
        directional.extend(dict(axis=AX[axis],k=i*dk1,power=float(x),power_per_k=float(x/dk1)) for i,x in enumerate(v))
    return rows,directional,dict(fft_power=float(p.sum(dtype=np.float64)),windowed_mean_square=float(expected),dk=dk,window=window)

def structure(B,lags,dx):
    rows=[]
    for ax in range(3):
        for lag in lags:
            if lag>=B.shape[ax+1]: continue
            lo=[slice(None)]*4; hi=lo.copy();lo[ax+1]=slice(None,-lag);hi[ax+1]=slice(lag,None)
            a=norm(B[tuple(hi)]-B[tuple(lo)]); a2=a*a; s2=mean(a2); s4=mean(a2*a2)
            rows.append(dict(axis=AX[ax],lag=lag,ell=lag*dx,count=a.size,S2=s2,S4=s4,flatness=s4/s2**2 if s2>0 else None))
    return rows

def pvi_max(B,lag):
    """Max of 3 directionally normalized, centered increments at common interior.
    Even lag required; no periodic wrap. Undefined if any direction has zero RMS.
    """
    if lag<2 or lag%2 or min(B.shape[1:])<=lag: raise ValueError('even PVI lag smaller than each dimension required')
    h=lag//2; interior=(slice(h,-h),)*3; shape=tuple(n-lag for n in B.shape[1:]); result=np.zeros(shape,'f4'); rms=[]
    for ax in range(3):
        lo=list(interior);hi=list(interior);lo[ax]=slice(None,-lag);hi[ax]=slice(lag,None)
        v=norm(B[(slice(None),*hi)]-B[(slice(None),*lo)]); scale=np.sqrt(mean(v*v));rms.append(float(scale))
        if scale>0: np.maximum(result,v/scale,out=result)
    if not all(x>0 for x in rms): result.fill(np.nan)
    return result,interior,rms

def reversal(B,r,floor):
    best=np.ones(B.shape[1:],'f4')
    for ax in range(3):
        if 2*r>=B.shape[ax+1]: continue
        a=[slice(None)]*3;b=a.copy();m=a.copy();a[ax]=slice(None,-2*r);b[ax]=slice(2*r,None);m[ax]=slice(r,-r)
        left=B[(slice(None),*a)];right=B[(slice(None),*b)];na=norm(left);nb=norm(right);cos=np.ones_like(na)
        np.divide(dot(left,right),na*nb,out=cos,where=(na>floor)&(nb>floor));best[tuple(m)]=np.minimum(best[tuple(m)],cos)
    return best

def fields(c,d):
    B,E,J=d['B'],d['E'],d['J']; b=norm(B);j=norm(J);ep=np.full_like(b,np.nan);np.divide(dot(E,B),b,out=ep,where=b>c['B_floor'])
    return j,ep,dot(J,E),b

def candidates(c,d,roi,j,ep,work):
    threshold=c.get('current_threshold');threshold=float(np.percentile(j,c.get('current_percentile',98))) if threshold is None else float(threshold)
    rev=reversal(d['B'],c.get('reversal_cells',3),c['B_floor']); mask=(j>threshold)&(rev<c.get('reversal_cosine',-.3))
    r=c.get('exclude_axis_radius_cells',0);yc,zc=c.get('jet_axis_raw_yz',[380,380]);
    if r>0:
        yy=np.arange(roi[2],roi[3])[:,None];zz=np.arange(roi[4],roi[5])[None,:];mask &= (((yy-yc)**2+(zz-zc)**2)>=r*r)[None,:,:]
    if c.get('candidate_x_min') is not None: mask[:max(0,int(c['candidate_x_min'])-roi[0])]=False
    labels,n=ndi.label(mask); sizes=np.bincount(labels.ravel());keep=sizes>=c.get('min_sheet_cells',5);keep[0]=False;mask=keep[labels];del labels
    labels,n=ndi.label(mask);origin=np.asarray(roi[::2]);rows=[]
    for i,sl in enumerate(ndi.find_objects(labels),1):
        loc=labels[sl]==i; peak=np.asarray(np.unravel_index(np.argmax(np.where(loc,j[sl],-np.inf)),loc.shape))+np.asarray([a.start for a in sl]); g=peak+origin
        w=work[sl][loc];e=ep[sl][loc];coords=np.column_stack(np.nonzero(loc)); cov=np.cov(coords.T) if len(coords)>1 else np.zeros((3,3));eig=np.maximum(np.linalg.eigvalsh(cov),0); dx=c['dx']
        rows.append(dict(site=i,cells=int(loc.sum()),x=int(g[0]),y=int(g[1]),z=int(g[2]),peak_J=float(j[tuple(peak)]),mean_abs_Epar=mean(np.abs(e[np.isfinite(e)])) if np.isfinite(e).any() else None,work_sum=float(w.sum(dtype=np.float64)*dx**3),positive_work_sum=float(np.maximum(w,0).sum(dtype=np.float64)*dx**3),rms_extent_minor=float(np.sqrt(eig[0])*dx),rms_extent_major=float(np.sqrt(eig[-1])*dx),touches_boundary=any(a.start==0 or a.stop==n for a,n in zip(sl,mask.shape))))
    return mask,rows,threshold

def conditional(pvi,j,ep,w,mask,bins):
    rows=[];valid=np.isfinite(pvi);total=int(valid.sum());totalpos=float(np.maximum(w[valid],0).sum(dtype=np.float64))
    for lo,hi in zip(bins[:-1],bins[1:]):
        sel=valid&(pvi>=lo)&(pvi<hi); n=int(sel.sum()); e=ep[sel];ww=w[sel];pos=float(np.maximum(ww,0).sum(dtype=np.float64)); fraction=n/total if total else None
        rows.append(dict(PVI_low=lo,PVI_high=hi if np.isfinite(hi) else None,count=n,volume_fraction=fraction,mean_J=mean(j[sel]) if n else None,mean_abs_Epar=mean(np.abs(e[np.isfinite(e)])) if np.isfinite(e).any() else None,mean_JE=mean(ww) if n else None,mean_positive_JE=pos/n if n else None,positive_work_fraction=pos/totalpos if totalpos else None,positive_work_enrichment=(pos/totalpos)/fraction if totalpos and fraction else None,candidate_fraction=mean(mask[sel]) if n else None))
    return rows

def line_samples(B,E,seeds,dx,floor,steps=160,ds=.5):
    """Static field line endpoints and sampled voltage; NOT reconnection rate."""
    axes=[np.arange(n,dtype=float) for n in B.shape[1:]]; bi=RegularGridInterpolator(axes,np.moveaxis(B,0,-1),bounds_error=False,fill_value=np.nan);ei=RegularGridInterpolator(axes,np.moveaxis(E,0,-1),bounds_error=False,fill_value=np.nan)
    def direction(p):
        b=bi(p[None])[0];v=np.linalg.norm(b);return b/v if np.isfinite(v) and v>floor else None
    for sid,seed in seeds:
        paths=[];stops=[]
        for sign in (-1,1):
            p=np.asarray(seed,float);path=[p.copy()];reason='step_limit'
            for _ in range(steps):
                v=direction(p)
                if v is None: reason='weak_B_or_boundary';break
                u=direction(p+sign*ds*v/2)
                if u is None: reason='weak_B_or_boundary';break
                q=p+sign*ds*u
                if direction(q) is None: reason='weak_B_or_boundary';break
                p=q;path.append(p.copy())
            paths.append(np.asarray(path));stops.append(reason)
        line=np.concatenate((paths[0][:0:-1],paths[1])); b=bi(line);e=ei(line);n=np.linalg.norm(b,axis=1);ep=np.full(len(line),np.nan);np.divide(np.sum(b*e,axis=1),n,out=ep,where=n>floor); dl=np.linalg.norm(np.diff(line,axis=0),axis=1)*dx
        voltage=float(np.sum(.5*(ep[:-1]+ep[1:])*dl)) if len(line)>1 and np.isfinite(ep).all() else None
        yield sid,line,ep,voltage,stops
