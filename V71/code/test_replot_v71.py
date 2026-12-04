import csv,json,tempfile,unittest
from pathlib import Path
import numpy as np
import pic_io_v7 as io
from test_v7 import writer,config
import replot_vectors_v71 as rp

class ReplotTests(unittest.TestCase):
    def test_existing_geometry(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);c=config(p);s=c['snapshots'][0];n=tuple(c['stored_shape']);x,y,z=np.indices(n);B=np.stack([x+1,y+1,z+1]).astype('f4');E=B*.1
            writer(p/'bfield_001',B);writer(p/'efield_001',E)
            for k,name in io.POP.items():writer(p/f'{name}_001',[np.ones(n),np.zeros(n),np.zeros(n),np.where(x==15,.3 if k[0]=='p' else -.3,0),np.ones(n)])
            src=p/'original';src.mkdir();(src/'settings.json').write_text(json.dumps(dict(config=c,arguments=dict(map_lag=4,exploratory=True))))
            cols=['run','suffix','region','front','x0','x1_exclusive','y0','y1_exclusive','z0','z1_exclusive']
            with (src/'time_metrics_v7.csv').open('w') as f:
                w=csv.writer(f);w.writerow(cols);w.writerow(['synthetic','001','fixed',20,14,26,2,18,2,18]);w.writerow(['synthetic','001','adaptive',20,10,26,2,18,2,18])
            before=(src/'time_metrics_v7.csv').read_bytes();out=p/'replots';rp.main([str(src),'--out',str(out),'--plane-y','9','--yz-x','16','--vector-stride','4','--no-component-maps']);self.assertEqual(before,(src/'time_metrics_v7.csv').read_bytes())
            for reg,start in [('fixed',14),('adaptive',10)]:
                q=out/reg/'synthetic'/'001';m=json.loads((q/'vector_plot_metadata.json').read_text());self.assertEqual(m['roi'][0],start);self.assertEqual(m['cuts'][0]['index'],9);self.assertTrue((q/'maps_yz_x0016.png').exists())
if __name__=='__main__':unittest.main(verbosity=2)
