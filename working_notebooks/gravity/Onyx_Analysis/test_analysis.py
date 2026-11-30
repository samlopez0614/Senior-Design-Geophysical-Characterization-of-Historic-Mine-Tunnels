import unittest
import numpy as np
from onyx_uncertainty import config,station_uncertainty,G
from onyx_forward import prism,void,projection
from onyx_interpolate import idw
class Tests(unittest.TestCase):
    def test_prism(self):
        o=np.array([[0.,0.,100.]])
        a=prism(o,np.zeros(2),0,2,2,-1,1,-2000)
        expected=G*(-2000)*8/100**2*1e8
        self.assertLess(a[0],0)
        np.testing.assert_allclose(a,expected,rtol=.001)
        np.testing.assert_allclose(prism(o,np.zeros(2),55,2,2,-1,1,2000),-a,rtol=1e-6)
    def test_layer_split(self):
        c=config(); o=np.array([[0.,0.,.3],[1.,2.,.5]])
        c['clay_density_kgm3']=2200
        a,t,b=void(o,np.zeros(2),0,5,35,20,5,2200,c)
        np.testing.assert_allclose(a,prism(o,np.zeros(2),35,20,c['tunnel_width_m'],b,t,c['void_density_kgm3']-2200),rtol=1e-8)
        np.testing.assert_allclose(a,void(o,np.zeros(2),0,5,35,20,5,2200,c,12)[0],atol=.001)
    def test_idw(self):
        c=config(); x=np.array([[0.,0.],[1.,0.],[0.,1.]])
        p,a=idw(x,np.ones(3)*4,np.array([[.2,.2],[2.,2.]]),np.ones(3),c)
        self.assertAlmostEqual(p[0],4); self.assertTrue(np.isnan(p[1]))
    def test_covariance(self):
        for g in ['grid1','grid2']:
            d,v,C=station_uncertainty(g,config())
            self.assertEqual(len(d),55); self.assertTrue(np.linalg.eigvalsh(C).min()>0)
            B,W,P=projection(d[['x_m','y_m']].to_numpy()-d[['x_m','y_m']].mean().to_numpy(),C,'plane')
            np.testing.assert_allclose(P@W@B,0,atol=1e-10)
if __name__=='__main__': unittest.main()
