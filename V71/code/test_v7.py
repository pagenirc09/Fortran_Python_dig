import tempfile,unittest,struct,json
from pathlib import Path
import numpy as np
import pic_io_v7 as io
import diagnostics_v7 as dg
import analyze_turbulence_reconnection_v7 as app

def writer(path,a):
    raw=b''.join(np.asarray(x,dtype='<f4').tobytes(order='F') for x in a)
    with open(path,'wb') as f:
        for i,off in enumerate(range(0,len(raw),1031)):
            b=raw[off:off+1031];n=len(b);f.write(struct.pack('<i',-n if off+n<len(raw) else n));f.write(b);f.write(struct.pack('<i',-n if i else n))

def config(folder,shape=(40,20,20)):
    return dict(stored_shape=list(shape),marker_bytes=4,endian='<',field_centering='collocated',moment_kind='number_flux',moment_center_axes=[[],[],[]],normalization_confirmed=False,E_scale=1.,B_scale=1.,J_scale=1.,density_scale=1.,flux_scale=1.,rho_scale=1.,dx=.1,field_energy_factor=1.,B_floor=1e-6,composition='pair',current_threshold=.3,reversal_cells=1,reversal_cosine=-.3,min_sheet_cells=2,snapshots=[dict(run='synthetic',suffix=f'{i:03}',time=float(i),folder=str(folder)) for i in (1,2)])
class Tests(unittest.TestCase):
    def test_reader_and_sign(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);c=config(p);s=c['snapshots'][0];n=tuple(c['stored_shape']);a=np.arange(np.prod(n),dtype='f4').reshape(n,order='F');writer(p/'bfield_001',[a,a+1,a+2]);r=[2,12,3,9,4,13];out=io.read_arrays(c,s,'bfield',r,[1],{3});np.testing.assert_equal(out[0],a[2:12,3:9,4:13]+1)
            writer(p/'efield_001',[a*0+1,a*0,a*0]);
            for k,name in io.POP.items():writer(p/f'{name}_001',[a*0+1,a*0+(2 if k[0]=='e' else 1),a*0,a*0,a*0])
            d=io.load(c,s,r);np.testing.assert_equal(d['J'][0],-2);np.testing.assert_equal(d['B'][0],a[2:12,3:9,4:13])
    def test_roi(self):
        r=io.regions(1100,10,100,50,25,[231,531,231,531],[1285,797,797]);self.assertEqual(r['adaptive'],[775,1150,231,531,231,531]);self.assertEqual(r['fixed'][:2],[1000,1150]);self.assertEqual(io.regions(200,1,100,50,25,[231,531,231,531],[1285,797,797])['adaptive'][:2],[100,250])
    def test_parseval(self):
        rng=np.random.default_rng(42)
        for nz in (11,12):
            B=rng.normal(size=(3,10,12,nz)).astype('f4');r,dr,m=dg.spectrum(B,.1,'none');self.assertAlmostEqual(m['fft_power'],float(np.mean(np.sum(B*B,axis=0))),places=5);self.assertAlmostEqual(sum(x['power'] for x in r),m['fft_power'],places=6)
            for axis in 'xyz':self.assertAlmostEqual(sum(x['power'] for x in dr if x['axis']==axis),m['fft_power'],places=6)
            _,_,m=dg.spectrum(B,.1,'hann');self.assertAlmostEqual(m['fft_power'],m['windowed_mean_square'],places=5)
    def test_mode(self):
        n=16;x=np.arange(n);B=np.zeros((3,n,8,8),'f4');B[0]=np.sin(2*np.pi*3*x/n)[:,None,None];_,d,_=dg.spectrum(B,1,'none');row=max([r for r in d if r['axis']=='x'],key=lambda r:r['power']);self.assertAlmostEqual(row['k'],2*np.pi*3/n)
    def test_flatness_and_pvi(self):
        x,y,z=np.indices((12,14,16));B=np.stack((x,y,z)).astype('f4');sf=dg.structure(B,[2,4],.1);self.assertTrue(all(r['flatness']==1 for r in sf));pv,sl,r=dg.pvi_max(B,4);np.testing.assert_allclose(pv,1);self.assertEqual(pv.shape,(8,10,12));self.assertEqual(r,[4,4,4])
    def test_condition(self):
        p=np.array([0,1,2,3,4,6,np.nan]);j=np.arange(7);e=np.ones(7);w=np.array([-1,2,-3,4,5,6,100]);mask=j>2;r=dg.conditional(p,j,e,w,mask,[0,1,2,3,4,6,np.inf]);self.assertEqual(sum(x['count'] for x in r),6);self.assertAlmostEqual(sum(x['positive_work_fraction'] for x in r),1);self.assertEqual(r[0]['mean_JE'],-1)
    def test_line_integral(self):
        B=np.zeros((3,12,10,10),'f4');B[0]=1;E=B*2;sid,line,ep,v,st=next(dg.line_samples(B,E,[('s',[5,5,5])],.1,1e-6,steps=4,ds=.5));self.assertAlmostEqual(v,.8);self.assertEqual(st,['step_limit','step_limit'])
    def test_candidate(self):
        c=config('.');B=np.zeros((3,10,10,10),'f4');B[1,:5]=1;B[1,5:]=-1;J=np.zeros_like(B);J[2,4:6]=1;E=np.zeros_like(B);E[2]=2;d=dict(B=B,E=E,J=J);j,ep,w,_=dg.fields(c,d);m,rows,th=dg.candidates(c,d,[1,11,1,11,1,11],j,ep,w);self.assertEqual(len(rows),1);self.assertEqual(int(m.sum()),200);self.assertAlmostEqual(rows[0]['work_sum'],.4)
    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);c=config(p);n=tuple(c['stored_shape']);rng=np.random.default_rng(7);x,y,z=np.indices(n);B=rng.normal(0,.1,size=(3,*n)).astype('f4');B[1]+=np.where(x<16,-1,1);E=B*.2
            for s in c['snapshots']:
                q=s['suffix'];writer(p/f'bfield_{q}',B);writer(p/f'efield_{q}',E)
                for k,name in io.POP.items():writer(p/f'{name}_{q}',[np.ones(n),np.zeros(n),np.zeros(n),np.where(x==15,.3 if k[0]=='p' else -.3,0),np.ones(n)])
            cp=p/'c.json';cp.write_text(json.dumps(c));out=p/'out';app.main([str(cp),'--out',str(out),'--exploratory','--injector','4','--advance','8','--behind','6','--ahead','4','--behind-growth','2','--transverse','2','18','2','18','--lags','1','2','4','--pvi-lags','2','4','--map-lag','2','--trace-sites','1','--trace-steps','4']);self.assertTrue((out/'time_metrics_v7.csv').exists());self.assertTrue((out/'adaptive/synthetic/002/maps_xz.png').exists());self.assertTrue((out/'fixed/synthetic/001/magnetic_spectrum.csv').exists())
if __name__=='__main__':unittest.main(verbosity=2)
