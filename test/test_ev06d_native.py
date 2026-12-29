"""Optional accelerator is a different numerical evaluator of the same rings."""
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'viz'))
from ev06d_native import build,NativeRing
from ev06d_transport import RingField,MovingModel


@unittest.skipUnless(shutil.which(os.environ.get('CC','cc')), 'optional C compiler unavailable')
class TestEV06DNative(unittest.TestCase):
    def test_native_value_and_gradient(self):
        with tempfile.TemporaryDirectory() as tmp:
            lib=build(Path(tmp)/'ring.so')
            n=NativeRing(lib)
            # Include axis limit, signed radius, near-coincident softened ring,
            # far panels and plane cancellation. Each source stays identical.
            r=np.array([0.,-1e-10,-.3,1.,2.,3.,15.,20.])
            z=np.array([.2,.3,.6,.1,1.2,2.,4.99,5.])
            sr=np.array([.8,2.,3.,150.,200.]);sz=np.array([.15,1.2,2.,-50.,-1600.])
            soft=np.array([0.,1e-4,.12,0.,0.]);w=np.array([.7,.1,.4,10.,20.])
            with patch.dict(os.environ,{},clear=False):
                os.environ.pop('EV06D_NATIVE',None)
                f=RingField(5.,30.,sr,sz,soft,w)
            a=f.evaluate(r,z,True);b=n.evaluate(5.,30.,r,z,sr,sz,soft,w,True)
            np.testing.assert_allclose(a[0],b[0],rtol=3e-11,atol=2e-10)
            np.testing.assert_allclose(a[1],b[1],rtol=3e-10,atol=2e-9)
            np.testing.assert_allclose(n.evaluate(5.,30.,r,z,sr,sz,soft,w,False),a[0],atol=2e-10)

    def test_native_same_coupled_fixed_point(self):
        # A small matched geometry, not an additional scored nanogap point.
        with tempfile.TemporaryDirectory() as tmp:
            lib=build(Path(tmp)/'ring.so')
            m=MovingModel(5,n=24,groups=6,segments=12,launch=.2,soft=.15)
            with patch.dict(os.environ,{},clear=False):
                os.environ.pop('EV06D_NATIVE',None)
                a=m.solve('planar_mg',25.)
            with patch.dict(os.environ,{'EV06D_NATIVE':str(lib)}):
                b=m.solve('planar_mg',25.)
            self.assertEqual(a['status'],'ok')
            self.assertEqual(b['status'],'ok')
            self.assertLess(abs(a['poisson_na']/b['poisson_na']-1),2e-6)
            self.assertLess(abs(a['max_path_shift_nm']-b['max_path_shift_nm']),1e-5)


if __name__=='__main__':
    unittest.main()
