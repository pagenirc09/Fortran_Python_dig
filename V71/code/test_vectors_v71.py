import unittest,tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import vector_maps_v71 as vm
import diagnostics_v7 as dg

class VectorTests(unittest.TestCase):
    def test_projection(self):
        x,y,z=np.indices((15,17,19));B=np.stack([100+x,200+y,300+z]);roi=[100,115,230,247,350,369]
        h,v,u,w,n,i=vm.plane_data(B,roi,'xz',235,110,True)
        np.testing.assert_equal(h,np.arange(-10,5));np.testing.assert_equal(u,100+x[:,5,:]);np.testing.assert_equal(w,300+z[:,5,:]);np.testing.assert_equal(n,200+y[:,5,:]);self.assertEqual(vm.extent(h,v),[-10.5,4.5,349.5,368.5])
        h,v,u,w,n,i=vm.plane_data(B,roi,'yz',106);np.testing.assert_equal(u,200+y[6]);np.testing.assert_equal(w,300+z[6]);np.testing.assert_equal(n,100+x[6]);self.assertEqual(vm.extent(h,v),[229.5,246.5,349.5,368.5])
    def test_maps(self):
        x,y,z=np.indices((15,17,19));B=np.stack([x+1,y+1,z+1]).astype('f4');E=B*.1;J=B*.2;d=dict(B=B,E=E,J=J,nej=np.ones(x.shape),npj=np.ones(x.shape));c=dict(B_floor=1e-6,field_centering='collocated');j,ep,w,b=dg.fields(c,d);pv,_,_=dg.pvi_max(B,4)
        a=SimpleNamespace(plane_y=235,yz_x=[106,120],yz_offsets=[],vector_stride=4,vector_reference=12.,head_relative=False,no_component_maps=False)
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);m=vm.plot_maps(p,c,dict(run='synthetic',suffix='010'),d,[100,115,230,247,350,369],110,'fixed',j,ep,w,pv,4,a);self.assertEqual(m['skipped_yz_x_outside_roi'],[120]);self.assertTrue((p/'maps_xz.png').exists());self.assertTrue((p/'maps_yz_x0106.png').exists());self.assertTrue((p/'magnetic_components_xz.png').exists());self.assertEqual(m['cuts'][0]['components'],['Bx','Bz']);self.assertEqual(m['cuts'][1]['components'],['By','Bz'])
if __name__=='__main__':unittest.main(verbosity=2)
