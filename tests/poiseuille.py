"""Real viscous-solver regression: pressure-driven planar channel, analytic Poiseuille flow.
Run with OpenFOAM available: python -m tests.poiseuille --output docs/poiseuille-validation.json
"""
import argparse,json,tempfile,re
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from backend.case import dictionary,field
from backend.runner import run_stage,residual_history
from backend.export import blocks

def solve(root,ny):
 p=Path(root)/str(ny);p.mkdir(parents=True)
 dictionary(p/'system/blockMeshDict',f'''scale 1; vertices ((0 0 0) (20 0 0) (20 1 0) (0 1 0) (0 0 .1) (20 0 .1) (20 1 .1) (0 1 .1)); blocks (hex (0 1 2 3 4 5 6 7) (80 {ny} 1) simpleGrading (1 1 1)); edges (); boundary (inlet {{ type patch; faces ((0 4 7 3)); }} outlet {{ type patch; faces ((1 2 6 5)); }} walls {{ type wall; faces ((0 1 5 4) (3 7 6 2)); }} frontBack {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }}); mergePatchPairs ();''')
 dictionary(p/'constant/transportProperties','transportModel Newtonian; nu [0 2 -1 0 0 0 0] 0.01;')
 dictionary(p/'constant/turbulenceProperties','simulationType laminar;')
 dictionary(p/'system/controlDict','application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1000; deltaT 1; writeControl timeStep; writeInterval 1000; writeFormat ascii; writePrecision 12; runTimeModifiable false;')
 dictionary(p/'system/fvSchemes','ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }')
 dictionary(p/'system/fvSolution','solvers { p { solver GAMG; tolerance 1e-11; relTol 0; smoother GaussSeidel; } U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-11; relTol 0; } } SIMPLE { nNonOrthogonalCorrectors 0; residualControl { p 1e-8; U 1e-8; } } relaxationFactors { fields { p .3; } equations { U .7; } }')
 field(p/'0/U','volVectorField','[0 1 -1 0 0 0 0]','(0.5 0 0)','inlet { type pressureInletOutletVelocity; value uniform (.5 0 0); } outlet { type pressureInletOutletVelocity; value uniform (.5 0 0); } walls { type noSlip; } frontBack { type empty; }')
 field(p/'0/p','volScalarField','[0 2 -2 0 0 0 0]','0.5','inlet { type fixedValue; value uniform 1; } outlet { type fixedValue; value uniform 0; } walls { type zeroGradient; } frontBack { type empty; }')
 run_stage(p,['blockMesh'],'blockMesh');q=run_stage(p,['checkMesh'],'checkMesh');log=run_stage(p,['simpleFoam','-noFunctionObjects'],'simpleFoam')
 (p/'case.foam').touch();r=vtk.vtkOpenFOAMReader();r.SetFileName(str(p/'case.foam'));r.UpdateInformation();r.EnableAllCellArrays();ts=r.GetTimeValues();r.UpdateTimeStep(ts.GetValue(ts.GetNumberOfTuples()-1));vol=max((b for b in blocks(r.GetOutput()) if isinstance(b,vtk.vtkUnstructuredGrid)),key=lambda b:b.GetNumberOfCells());cc=vtk.vtkCellCenters();cc.SetInputData(vol);cc.Update();xyz=vtk_to_numpy(cc.GetOutput().GetPoints().GetData());u=vtk_to_numpy(vol.GetCellData().GetArray('U'))[:,0];sel=abs(xyz[:,0]-10)<.14;y=xyz[sel,1];analytic=2.5*y*(1-y);err=np.linalg.norm(u[sel]-analytic)/np.linalg.norm(analytic)
 hist=residual_history(log);last={r['field']:r['initial'] for r in hist}
 cross=float(np.max(np.abs(vtk_to_numpy(vol.GetCellData().GetArray('U'))[:,1])))
 continuity=re.findall(r'time step continuity errors : sum local = ([\d.eE+-]+), global = ([\d.eE+-]+)',log)
 return {'residuals':last,'maximumCrossStreamSpeed':cross,'lastLocalContinuityError':float(continuity[-1][0]),'lastGlobalContinuityError':float(continuity[-1][1]),'ny':ny,'cells':vol.GetNumberOfCells(),'relativeL2VelocityError':float(err),'maximumAbsoluteVelocityError':float(np.max(abs(u[sel]-analytic))),'solverResidualControlPassed':'SIMPLE solution converged' in log,'meshCheckPassed':'Mesh OK.' in q,'reference':'U(y)=Δp/(2ρνL) y(H−y); H=1m, L=20m, Δp/ρ=1 m²/s², ν=.01 m²/s','sampleAt':'x=10m; finite-volume cell centres'}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--output',default='docs/poiseuille-validation.json');a=ap.parse_args()
 with tempfile.TemporaryDirectory(prefix='flowlab-poiseuille-') as tmp:rows=[solve(tmp,n) for n in [16,32]]
 passed=all(r['meshCheckPassed'] and r['residuals']['Ux']<1e-6 and r['residuals']['p']<1e-6 and r['maximumCrossStreamSpeed']<1e-6 and r['lastLocalContinuityError']<1e-8 for r in rows) and rows[1]['relativeL2VelocityError']<.005 and rows[1]['relativeL2VelocityError']<rows[0]['relativeL2VelocityError']
 report={'benchmark':'Viscous pressure-driven planar Poiseuille channel','levels':rows,'passed':passed,'criterion':'checkMesh; streamwise and pressure residual <1e-6; max absolute cross-stream speed <1e-6 m/s; local continuity <1e-8; fine relative velocity L2 error <0.5%; decreasing error on refinement','zeroComponentNote':'The analytic transverse velocity is zero, so its normalized component residual is unsuitable near roundoff. Raw SIMPLE residualControl status is preserved; the benchmark gates measured absolute transverse speed instead.','scope':'Validates laminar viscous finite-volume solver/wiring; not the aircraft SST model or aircraft performance.'};Path(a.output).parent.mkdir(exist_ok=True,parents=True);Path(a.output).write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2));assert passed
