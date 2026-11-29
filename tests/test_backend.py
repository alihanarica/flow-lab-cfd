import unittest,tempfile
from pathlib import Path
from backend.case import make_case
from backend.runner import residual_history
from fastapi.testclient import TestClient
from backend.server import app
TET={'vertices':[0,0,0,1,0,0,0,1,0,0,0,1],'indices':[0,2,1,0,1,3,0,3,2,1,2,3]}
class CFDContracts(unittest.TestCase):
 def test_unitful_atmosphere_and_oblique_boundary(self):
  with tempfile.TemporaryDirectory() as t:
   p=Path(t);m=make_case(p,TET,{'speed':50,'alpha':4,'beta':3,'quality':'preview','geometryApproximate':False})
   self.assertAlmostEqual(m['params']['air']['rho'],1.225,places=3)
   self.assertGreater(m['U'][2],0);self.assertGreater(m['U'][1],0)
   self.assertIn('noSlip',(p/'0/U').read_text());self.assertIn('kOmegaSST',(p/'constant/turbulenceProperties').read_text());self.assertTrue((p/'system/snappyHexMeshDict').exists())
 def test_invalid_geometry_and_mach_are_rejected(self):
  with tempfile.TemporaryDirectory() as t:
   with self.assertRaises(ValueError):make_case(t,{'vertices':TET['vertices'],'indices':TET['indices'][:-3]}, {})
   with self.assertRaises(ValueError):make_case(t,TET,{'speed':100,'altitude':11000})
 def test_residual_parser_preserves_initial_and_final(self):
  h=residual_history('Time = 9\nsmoothSolver: Solving for Ux, Initial residual = 0.01, Final residual = 2e-7, No Iterations 2')
  self.assertEqual(h,[{'iteration':9,'field':'Ux','initial':.01,'final':2e-7}])
 def test_api_unknown_job_and_health(self):
  with TestClient(app) as client:
   self.assertEqual(client.get('/api/jobs/not-a-path').status_code,404)
   r=client.get('/api/health');self.assertEqual(r.status_code,200);self.assertIn('available',r.json())
   r=client.post('/api/jobs',content='{}',headers={'Content-Type':'application/json','Content-Length':str(36*1024*1024)});self.assertEqual(r.status_code,413)
if __name__=='__main__':unittest.main()
