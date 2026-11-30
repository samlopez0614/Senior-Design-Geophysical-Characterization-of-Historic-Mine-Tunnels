import unittest
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin

from onyx_reduce import relief_gz, mapping_table, sample_dem, latitude_gravity_mgal, reduce_readings, Settings


class Tests(unittest.TestCase):
    def test_prism_sign_and_flat(self):
        bounds = np.array([[-1.,1.,-1.,1.]])
        a=relief_gz(bounds,np.array([.40]),0,0,1,0,2670)
        b=relief_gz(bounds,np.array([-.40]),0,0,1,0,2670)
        self.assertGreater(a,0)  # positive relief below sensor pulls downward
        self.assertLess(b,0)     # missing mass below sensor reduces downward attraction
        self.assertEqual(relief_gz(bounds,np.array([0.]),0,0,1,0,2670),0)
        self.assertAlmostEqual(relief_gz(bounds,np.array([.40]),0,0,1,0,5340),2*a)

    def test_surface_height_origin_invariant(self):
        bounds=np.array([[-1.,1.,-1.,1.]])
        self.assertAlmostEqual(relief_gz(bounds,np.array([2109.]),0,0,2110,2108.6,2670),
                               relief_gz(bounds,np.array([.4]),0,0,1.4,0.,2670))

    def test_mapping_candidates(self):
        m=mapping_table('grid2','candidate').set_index(['line','station'])
        self.assertEqual(m.loc[(4,0),'gps_name'],'grid2_44')
        self.assertEqual(m.loc[(4,10),'gps_name'],'grid2_34')
        self.assertEqual(m.loc[(2,1),'gps_name'],'grid2_22')
        self.assertEqual(m.gps_name.nunique(),55)

    def test_explicit_base_interpolation_and_closure(self):
        rows=pd.DataFrame(dict(timestamp=pd.to_datetime(['2026-10-17 '+t for t in
            ('10:00:00','10:00:00','11:00:00','12:00:00','12:00:00')]),
            time=['10:00:00','10:00:00','11:00:00','12:00:00','12:00:00'],
            line=[0,0,1,0,0],station=[0,0,1,1,1],is_base=[True,True,False,True,True],
            grav_mgal=[100.,100.,101.25,102.,102.],tide_dump_mgal=0.,onboard_terrain_mgal=0.,
            flag_sd=False,flag_tilt=False,flag_reject_fraction=False))
        result,d,info=reduce_readings(rows,'grid1',{'Survey name':'onyxgrid1'},Settings())
        np.testing.assert_allclose(result.gravity_drift_relative_mgal,[0,0,.25,0,0])
        self.assertAlmostEqual(info['apparent_rate_mgal_hr'],1)

    def test_nodata_not_an_elevation(self):
        p=pd.DataFrame({'lon':[-105.], 'lat':[0.], 'gps_ground_m':[0.]})
        with tempfile.TemporaryDirectory() as td:
            fn=Path(td)/'small.tif'
            with rasterio.open(fn,'w',driver='GTiff',height=4,width=4,count=1,dtype='float32',
                               transform=from_origin(499998,2,1,1),crs='EPSG:26913',nodata=-9999) as d:
                d.write(np.full((4,4),-9999,dtype='float32'),1)
            a,_=sample_dem(p,fn)
            self.assertTrue(np.isnan(a.dem_z_m.iloc[0]))

    def test_latitude_northern_gravity_increases(self):
        self.assertGreater(latitude_gravity_mgal(40.001),latitude_gravity_mgal(40.))


if __name__=='__main__':
    unittest.main()
