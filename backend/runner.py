"""Run real OpenFOAM binaries; never substitute an algebraic field on failure."""
import os, subprocess, time, re, json, signal, shutil
from pathlib import Path
from .case import make_case
ROOT=Path(__file__).resolve().parents[1]

def foam_env():
    env=os.environ.copy();root=env.get('FLOWLAB_FOAM_ROOT')
    if root:
        root=Path(root);prefix=root/'usr'
        env['PATH']=str(prefix/'bin')+os.pathsep+env.get('PATH','')
        env['LD_LIBRARY_PATH']=str(prefix/'lib/dummy')+os.pathsep+str(prefix/'lib')+os.pathsep+env.get('LD_LIBRARY_PATH','')
        env['WM_PROJECT_DIR']=str(prefix/'share/openfoam');env['WM_PROJECT_VERSION']='v1912';env['FOAM_ETC']=str(prefix/'share/openfoam/etc')
    elif Path('/usr/share/openfoam/etc').exists():
        env.setdefault('WM_PROJECT_DIR','/usr/share/openfoam');env.setdefault('WM_PROJECT_VERSION','v1912')
    return env

def availability():return {k:shutil.which(k,path=foam_env().get('PATH')) is not None for k in ['blockMesh','surfaceCheck','surfaceFeatureExtract','snappyHexMesh','checkMesh','simpleFoam']}

def run_stage(case, command, stage, callback=lambda **k:None, cancelled=lambda:False, timeout=1800):
    case=Path(case);env=foam_env();name=command[0];exe=shutil.which(name,path=env['PATH'])
    if not exe:raise RuntimeError('OpenFOAM executable missing: '+name)
    log=case/('log.'+stage);callback(stage=stage,detail='Running '+name)
    started=time.monotonic()
    with log.open('w') as f:
        proc=subprocess.Popen([exe,*command[1:],'-case',str(case)],stdout=f,stderr=subprocess.STDOUT,env=env,cwd=case,start_new_session=True)
        try:
            while proc.poll() is None:
                if cancelled():raise InterruptedError('Cancelled')
                if time.monotonic()-started>timeout:raise TimeoutError(stage+' time limit exceeded')
                time.sleep(.2)
        except BaseException:
            os.killpg(proc.pid,signal.SIGTERM)
            try:proc.wait(timeout=5)
            except subprocess.TimeoutExpired:os.killpg(proc.pid,signal.SIGKILL)
            raise
    text=log.read_text(errors='replace')
    if proc.returncode or 'FOAM FATAL' in text:raise RuntimeError(stage+' failed:\n'+text[-2200:])
    return text

def residual_history(text):
    history=[];iteration=0
    for line in text.splitlines():
        t=re.match(r'Time = ([\d.eE+-]+)',line)
        if t:iteration=int(float(t.group(1)))
        m=re.search(r'Solving for (\w+), Initial residual = ([\d.eE+-]+), Final residual = ([\d.eE+-]+)',line)
        if m:history.append({'iteration':iteration,'field':m.group(1),'initial':float(m.group(2)),'final':float(m.group(3))})
    return history

def run_case(case,mesh=None,params=None,callback=lambda **k:None,cancelled=lambda:False):
    case=Path(case)
    if mesh is not None:make_case(case,mesh,params or {})
    started=time.monotonic()
    surface=run_stage(case,['surfaceCheck','-checkSelfIntersection','constant/triSurface/body.stl'],'surfaceCheck',callback,cancelled)
    if 'Surface is closed.' not in surface or 'Surface is not self-intersecting' not in surface:
        raise RuntimeError('Surface closure/self-intersection check did not pass. Inspect log.surfaceCheck; no mesh or solution released.')
    run_stage(case,['blockMesh'],'blockMesh',callback,cancelled)
    run_stage(case,['surfaceFeatureExtract'],'surfaceFeatureExtract',callback,cancelled)
    meshing=run_stage(case,['snappyHexMesh','-overwrite'],'snappyHexMesh',callback,cancelled)
    quality=run_stage(case,['checkMesh','-allTopology','-meshQuality'],'checkMesh',callback,cancelled)
    if 'Failed ' in quality or 'Mesh OK.' not in quality:raise RuntimeError('checkMesh did not pass. Inspect log.checkMesh; no solution released.')
    full_quality=run_stage(case,['checkMesh','-allGeometry','-allTopology'],'checkMeshExtended',callback,cancelled)
    solver=run_stage(case,['simpleFoam','-noFunctionObjects'],'simpleFoam',callback,cancelled)
    callback(stage='postprocess',detail='Exporting actual finite-volume field')
    return finalize(case,time.monotonic()-started)

def finalize(case,elapsed=None):
    case=Path(case)
    solver=(case/'log.simpleFoam').read_text();meshing=(case/'log.snappyHexMesh').read_text();quality=(case/'log.checkMesh').read_text();full_quality=(case/'log.checkMeshExtended').read_text()
    meta=json.loads((case/'case-meta.json').read_text());
    if elapsed is None:
        clocks=re.findall(r'ClockTime = ([\d.]+) s',solver);meshtime=re.findall(r'Finished meshing in = ([\d.]+) s',meshing);elapsed=(float(clocks[-1]) if clocks else 0)+(float(meshtime[-1]) if meshtime else 0)
    hist=residual_history(solver);last={}
    for row in hist:last[row['field']]=row['initial']
    # OpenFOAM SIMPLE's own residualControl is the gate; completing an iteration budget is not convergence.
    converged='SIMPLE solution converged' in solver
    cells=re.search(r'^\s*cells:\s*(\d+)',quality,re.M)
    layers=re.findall(r'Added\s+(\d+)\s+(?:out of.*?\s)?cells',meshing)
    diagnostic={'engine':'OpenFOAM simpleFoam v1912','equations':'steady incompressible Reynolds-averaged Navier-Stokes','turbulenceModel':'kOmegaSST','wallCondition':'noSlip with k/omega/nut wall functions','functionObjectsDisabled':True,'functionObjectsNote':'Debian v1912 SHA1 stream bug affects functionObjects. Solver runs with -noFunctionObjects; wall pressure and volume field are read directly through VTK; no synthetic yPlus or forces are supplied.','cells':int(cells.group(1)) if cells else None,'meshCheckPassed':True,'converged':converged,'iterations':max((x['iteration'] for x in hist),default=0),'residuals':last,'residualHistory':hist,'seconds':elapsed,'layerLogExcerpt':'\n'.join(line for line in meshing.splitlines() if re.search(r'layer|Layer|Extrud|extrud',line))[-5000:],'meshQualityLog':quality[-6000:],'extendedGeometryLog':full_quality[-6000:],'limitations':['Approximate clean airframe, no manufacturer CAD','Propeller blades/rotating forcing, engine inlet/exhaust and landing gear omitted','Steady RANS cannot establish transient stall dynamics','Grid/domain independence and aircraft experimental validation not established; coarse preview is not an aerodynamic performance certificate']}
    layerrows=re.findall(r'^body\s+(\d+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)',meshing,re.M)
    if layerrows:
        facecount,meanlayers,thickness,fraction=map(float,layerrows[-1]);diagnostic['boundaryLayers']={'wallFaces':int(facecount),'meanLayerCount':meanlayers,'reportedMeanThicknessMetres':thickness,'hasAnyLayers':meanlayers>0,'requested':meta['requestedLayers']}
    diagnostic['extendedGeometryChecksPassed']='Failed ' not in full_quality
    if not diagnostic.get('boundaryLayers',{}).get('hasAnyLayers',False):diagnostic['limitations'].append('No prism boundary layers survived meshing; near-wall gradients are under-resolved and forces must not be trusted.')
    diagnostic['continuityTail']=[l for l in solver.splitlines() if 'time step continuity errors' in l][-1:]
    meta['diagnostics']=diagnostic;(case/'diagnostics.json').write_text(json.dumps(meta,indent=2))
    # Post-processing is outside OpenFOAM functionObjects for Debian v1912 compatibility.
    from .export import export_case
    result=export_case(case,meta)
    (case/'result.json').write_text(json.dumps(result,separators=(',',':'),allow_nan=False))
    return result

if __name__=='__main__':
    import argparse,trimesh
    ap=argparse.ArgumentParser();ap.add_argument('--model',default='tb3',choices=['tb3','akinci','kizilelma']);ap.add_argument('--quality',default='preview');ap.add_argument('--iterations',type=int,default=500);ap.add_argument('--case',required=True);args=ap.parse_args()
    t=trimesh.load(ROOT/f'assets/geometry/{args.model}.stl',force='mesh');mesh={'vertices':t.vertices.ravel().tolist(),'indices':t.faces.ravel().tolist()}
    r=run_case(args.case,mesh,{'model':args.model,'quality':args.quality,'iterations':args.iterations,'speed':50,'alpha':4,'beta':0,'altitude':0},lambda **x:print(x,flush=True));print({k:r.get(k) for k in ['engine','volumeCells','converged','iterations','seconds']},flush=True)
