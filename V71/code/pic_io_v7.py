"""Independent ROI reader adapted from the V4/V5 segmented Fortran reader."""
import bisect, struct, itertools
from pathlib import Path
import numpy as np

POP = {'ea':'lecs3D','ej':'lecj3D','pa':'ions3D','pj':'ionj3D'}
class Record:
    def __init__(self,path,marker=4,endian='<'):
        self.path=Path(path); self.f=open(path,'rb'); self.segs=[]; self.starts=[]; self.n=0
        fmt=endian+{4:'i',8:'q'}[marker]; size=self.path.stat().st_size
        try:
            while True:
                b=self.f.read(marker)
                if len(b)!=marker: raise ValueError(f'{path}: incomplete record header')
                lead=struct.unpack(fmt,b)[0]; n=abs(lead); off=self.f.tell()
                if n==0 or off+n+marker>size: raise ValueError(f'{path}: invalid record length')
                self.f.seek(n,1); trail=struct.unpack(fmt,self.f.read(marker))[0]
                if abs(trail)!=n or (trail<0)!=bool(self.segs): raise ValueError(f'{path}: inconsistent subrecord markers')
                self.starts.append(self.n); self.segs.append((off,n)); self.n+=n
                if lead>=0: break
            if size!=self.f.tell(): raise ValueError(f'{path}: unexpected trailing record(s)')
        except Exception:
            self.f.close(); raise
    def __enter__(self): return self
    def __exit__(self,*exc): self.f.close()
    def read(self,start,n):
        if start<0 or start+n>self.n: raise ValueError('payload out of range')
        out=bytearray()
        while n:
            i=bisect.bisect_right(self.starts,start)-1; off,length=self.segs[i]; local=start-self.starts[i]
            take=min(n,length-local); self.f.seek(off+local); b=self.f.read(take)
            if len(b)!=take: raise IOError('short read')
            out.extend(b); start+=take; n-=take
        return out

def read_arrays(c,s,name,roi,indices,allowed):
    nx,ny,nz=c['stored_shape']; cells=nx*ny*nz
    x0,x1,y0,y1,z0,z1=roi
    if not all(0<=roi[2*i]<roi[2*i+1]<=c['stored_shape'][i] for i in range(3)): raise ValueError(f'bad ROI {roi}')
    out=np.empty((len(indices),x1-x0,y1-y0,z1-z0),np.float32,order='F')
    with Record(Path(s['folder'])/f"{name}_{s['suffix']}",c['marker_bytes'],c['endian']) as r:
        count,rem=divmod(r.n,4*cells)
        if rem or count not in allowed or max(indices)>=count: raise ValueError(f'{r.path}: unexpected payload arrays={count}, remainder={rem}')
        for j,k in enumerate(indices):
            for z in range(z0,z1):
                for y in range(y0,y1):
                    off=4*(k*cells+x0+nx*(y+ny*z))
                    out[j,:,y-y0,z-z0]=np.frombuffer(r.read(off,4*(x1-x0)),dtype=c['endian']+'f4')
    if not np.isfinite(out).all(): raise ValueError(f'{name}: nonfinite data')
    return out

def center(a,axes):
    q=np.zeros(tuple(n-1 for n in a.shape),np.float32)
    for off in itertools.product(*[(0,1) if j in axes else (1,) for j in range(3)]):
        q+=a[tuple(slice(v,v+n) for v,n in zip(off,q.shape))]/(2**len(axes))
    return q

def validate(c,exploratory):
    for k in ['dx','B_scale','E_scale','J_scale','density_scale','B_floor','field_energy_factor']:
        if not np.isfinite(c[k]) or c[k]<=0: raise ValueError(f'bad {k}')
    if c['field_centering'] not in ('yee_backward','collocated'): raise ValueError('unknown field centering')
    if c['moment_kind'] not in ('number_flux','signed_current'): raise ValueError('unknown moment kind')
    if c['composition']!='pair': raise ValueError('V7 supports equal-mass pair runs only; electron-ion weights not verified')
    if len(c['moment_center_axes'])!=3 or any(len(set(a))!=len(a) or any(i not in (0,1,2) for i in a) for a in c['moment_center_axes']): raise ValueError('bad moment centering')
    if c['moment_kind']=='number_flux' and not np.isclose(c['J_scale'],c['rho_scale']*c['flux_scale']): raise ValueError('inconsistent number-flux current scale')
    req=['binary_layout','coordinate_mapping','field_space_time_centering','moments_and_weights','field_current_charge_scales','time_and_length_units','injector_and_boundary_exclusion']
    if not exploratory and (not c.get('normalization_confirmed') or not all(c.get('verified',{}).get(k) for k in req) or not c.get('verification_notes','').strip()): raise ValueError('Unverified physical inputs: use --exploratory; do not set verification flags without source evidence')

def load(c,s,roi):
    halo=[v-1 if i%2==0 else v for i,v in enumerate(roi)]
    yee=c['field_centering']=='yee_backward'; d={}
    for name,scale in [('E','E_scale'),('B','B_scale')]:
        raw=read_arrays(c,s,'efield' if name=='E' else 'bfield',halo,[0,1,2],{3})
        d[name]=np.stack([center(raw[i],([i] if name=='E' else [j for j in range(3) if j!=i]) if yee else []) for i in range(3)])*c[scale]
        del raw
    for key,name in POP.items():
        raw=read_arrays(c,s,name,halo,[0,1,2,3],{4,5})
        n=center(raw[0],[])*c['density_scale']; j=np.stack([center(raw[i+1],c['moment_center_axes'][i]) for i in range(3)])*c['J_scale']
        if np.any(n<0): raise ValueError(f'{name}: negative density')
        if c['moment_kind']=='number_flux' and key[0]=='e': j*=-1
        d['n'+key]=n; d['J'+key]=j; del raw
    d['J']=sum(d['J'+k] for k in POP)
    return d

def regions(front,nst,behind,ahead,growth,transverse,shape):
    out={'fixed':[front-behind,front+ahead,*transverse], 'adaptive':[front-behind-growth*(nst-1),front+ahead,*transverse]}
    for r in out.values():
        if not all(1<=r[2*i]<r[2*i+1]<=shape[i] and r[2*i+1]-r[2*i]>=5 for i in range(3)): raise ValueError(f'ROI outside stored grid or too small: {r}')
    return out

def subset(d,outer,inner):
    sl=tuple(slice(inner[2*i]-outer[2*i],inner[2*i+1]-outer[2*i]) for i in range(3))
    return {k:v[(slice(None),*sl)] if v.ndim==4 else v[sl] for k,v in d.items()}

def measure_front(c,s,roi,threshold,min_planes):
    n=0
    for key in ('ej','pj'):
        a=read_arrays(c,s,POP[key],roi,[0],{4,5})[0]
        n=n+a.mean(axis=(1,2),dtype=np.float64)*c['density_scale']; del a
    hits=np.flatnonzero(n>=threshold); groups=np.split(hits,np.where(np.diff(hits)!=1)[0]+1)
    good=[g for g in groups if len(g)>=min_planes]
    if not good or good[-1][-1]==len(n)-1: raise ValueError('density front missing or at search boundary')
    return roi[0]+int(good[-1][-1])
