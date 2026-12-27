import pathlib,sys,unittest
import numpy as np
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"scripts"))
from step03g_robustness import batch_terms,draws,evaluate,deletion,source_standardized,GENES

class TestRobustness(unittest.TestCase):
    def test_batch_support(self):
        w0=np.array([[1.,0.],[.5,.5]])
        w1=np.array([[0.,1.],[.5,.5]])
        c0=w0*20;c1=w1*10
        x,s=batch_terms(w0,c0,w1,c1)
        np.testing.assert_allclose(x[:,0],[-10,-10])
        np.testing.assert_allclose(x[:,3],[-10,0])
        np.testing.assert_array_equal(s,[0,2])
    def test_draws(self):
        x=draws(np.random.default_rng(1),5,10)
        np.testing.assert_allclose(x.sum(1),1)
    def fixture(self):
        a=np.zeros((3,2,2+2*len(GENES)),dtype=np.int64)
        a[:,0,0]=100;a[:,0,1]=1000;a[:,0,2]=np.array([1,2,3])
        b=a.copy();b[:,0,2]=0
        return a,b
    def test_bootstrap_and_delete(self):
        a,b=self.fixture();r=np.random.default_rng(1)
        x,ci,_,_=evaluate(a,b,"UMI_CPM","GATAD2B",draws(r,3,1000),draws(r,3,1000))
        self.assertAlmostEqual(x[0],-2000)
        self.assertAlmostEqual(x[2],-2000)
        self.assertLess(ci[1,0],0)
        z=deletion(a,b,"UMI_CPM","GATAD2B")
        self.assertEqual(len(z),6);self.assertTrue((z[:,0]<0).all())
    def test_equal_source(self):
        x=[(np.array([1.,2.,3.]),np.array([3.,4.,5.])),
           (np.arange(10.),np.arange(10.)-4)]
        est,ci,p=source_standardized(x,np.random.default_rng(2),1000,1000)
        self.assertAlmostEqual(est,-1);self.assertTrue(0<p<=1)
