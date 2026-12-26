import pathlib,sys,unittest
import numpy as np
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"scripts"))
from step03f_decomposition import decompose,group_moments,GENES

class TestDecomposition(unittest.TestCase):
    def test_composition(self):
        a,b=np.array([.8,.2]),np.array([.2,.8])
        r=np.array([20.,10.])
        _,_,c,w,s,d,_=decompose(a,a*r,b,b*r)
        np.testing.assert_allclose(c.sum(),-6)
        np.testing.assert_allclose(w,0)
        np.testing.assert_allclose(s,0)
        np.testing.assert_allclose(c+w+s,d)
    def test_rate(self):
        a=np.array([.5,.5]); c0=a*np.array([10.,20.]); c1=a*np.array([20.,30.])
        _,_,c,w,s,d,_=decompose(a,c0,a,c1)
        np.testing.assert_allclose(c,0)
        np.testing.assert_allclose(w.sum(),10)
    def test_exclusive(self):
        a,b=np.array([1.,0.]),np.array([0.,1.])
        r0,r1,c,w,s,d,common=decompose(a,np.array([20.,0.]),b,np.array([0.,10.]))
        self.assertTrue(np.isnan(r0[1]))
        self.assertFalse(common.any())
        np.testing.assert_allclose(s,[-20,10])
        np.testing.assert_allclose(c+w+s,d)
    def test_equal_donor(self):
        a=np.zeros((2,2,2+2*len(GENES)),dtype=np.int64)
        a[0,0,:3]=[10,100,1]; a[1,1,:3]=[100,10000,1000]
        w,c=group_moments(a,"UMI_CPM","GATAD2B")
        np.testing.assert_allclose(w,[.5,.5])
        np.testing.assert_allclose(c,[5000,50000])
    def test_invalid(self):
        with self.assertRaises(ValueError):
            decompose(np.array([0.,1.]),np.array([1.,2.]),np.array([1.,0.]),np.array([2.,0.]))
