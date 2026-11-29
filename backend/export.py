"""Read the solved OpenFOAM volume field using VTK; trace its velocity field."""
import json,re,datetime
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial import cKDTree

def blocks(obj):
    if isinstance(obj,vtk.vtkMultiBlockDataSet):
        for i in range(obj.GetNumberOfBlocks()):
            b=obj.GetBlock(i)
            if b is not None:yield from blocks(b)
    elif isinstance(obj,vtk.vtkDataSet):yield obj

def rounded(a,d=7):return np.round(np.asarray(a),d).tolist()
def export_case(case,meta):
    case=Path(case);reader=vtk.vtkOpenFOAMReader();reader.SetFileName(str(case/'case.foam'));reader.SetCreateCellToPoint(1);reader.UpdateInformation();reader.EnableAllCellArrays();reader.EnableAllPatchArrays();reader.SetSkipZeroTime(1)
    times=reader.GetTimeValues();latest=times.GetValue(times.GetNumberOfTuples()-1) if times and times.GetNumberOfTuples() else 0
    if latest<=0:raise RuntimeError('No solved OpenFOAM time directory')
    reader.UpdateTimeStep(latest);datasets=list(blocks(reader.GetOutput()));volume=max((x for x in datasets if isinstance(x,vtk.vtkUnstructuredGrid)),key=lambda x:x.GetNumberOfCells())
    if volume.GetNumberOfCells()<1:raise RuntimeError('Empty volume mesh')
    cpfilter=vtk.vtkCellDataToPointData();cpfilter.SetInputData(volume);cpfilter.PassCellDataOn();cpfilter.Update();flow=cpfilter.GetOutput();U=flow.GetPointData().GetArray('U')
    if U is None:raise RuntimeError('Solved velocity field U is missing')
    flow.GetPointData().SetActiveVectors('U')
    geom=json.loads((case/'constant/geometry.json').read_text());vs=np.array(geom['vertices']).reshape(-1,3);fs=np.array(geom['indices']).reshape(-1,3);centers=vs[fs].mean(axis=1)
    boundary=[x for x in datasets if x is not volume and x.GetNumberOfCells()>0 and x.GetCellData().GetArray('p') is not None]
    bpts=[];bpressure=[];byp=[]
    for surface in boundary:
        cc=vtk.vtkCellCenters();cc.SetInputData(surface);cc.Update();pts=vtk_to_numpy(cc.GetOutput().GetPoints().GetData());arr=vtk_to_numpy(surface.GetCellData().GetArray('p'))
        # Exclude outer domain patches: only cells close to the body bounding box belong to its wall.
        lo=np.array(meta['box']['lo']);hi=np.array(meta['box']['hi']);eps=max(hi-lo)*.01
        use=((pts>=lo-eps)&(pts<=hi+eps)).all(axis=1)
        if use.any():bpts.extend(pts[use]);bpressure.extend(arr[use]);yp=surface.GetCellData().GetArray('yPlus');byp.extend(vtk_to_numpy(yp)[use] if yp else [])
    if not bpts:raise RuntimeError('No body wall pressure data exported')
    distance,nearest=cKDTree(np.asarray(bpts)).query(centers);speed=meta['params']['speed'];cp=2*np.asarray(bpressure)[nearest]/speed**2
    # Seeds close to the body, within the solved volume. vtkStreamTracer integrates interpolated FV velocities.
    lo=np.array(meta['box']['lo']);hi=np.array(meta['box']['hi']);D=max(hi-lo);c=(lo+hi)/2
    seeds=vtk.vtkPoints();ny=12;nz=6
    for z in np.linspace(c[2]-max((hi-lo)[2]*.8,D*.07),c[2]+max((hi-lo)[2]*.8,D*.07),nz):
        for y in np.linspace(c[1]-(hi-lo)[1]*.58,c[1]+(hi-lo)[1]*.58,ny):seeds.InsertNextPoint(lo[0]-D*.65,y,z)
    seed=vtk.vtkPolyData();seed.SetPoints(seeds)
    trace=vtk.vtkStreamTracer();trace.SetInputData(flow);trace.SetSourceData(seed);trace.SetInputArrayToProcess(0,0,0,vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS,'U');trace.SetIntegratorTypeToRungeKutta45();trace.SetIntegrationDirectionToForward();trace.SetMaximumPropagation(D*3.2);trace.SetMaximumNumberOfSteps(3000);trace.SetInitialIntegrationStep(.15);trace.SetMinimumIntegrationStep(.01);trace.SetMaximumIntegrationStep(.4);trace.SetMaximumError(1e-6);trace.SetTerminalSpeed(speed*1e-5);trace.Update()
    out=trace.GetOutput();pts=vtk_to_numpy(out.GetPoints().GetData()) if out.GetNumberOfPoints() else np.empty((0,3));arr=out.GetPointData().GetArray('U');vel=vtk_to_numpy(arr) if arr else None;lines=out.GetLines();ids=vtk.vtkIdList();paths=[];lines.InitTraversal()
    while lines.GetNextCell(ids):
        ii=[ids.GetId(i) for i in range(ids.GetNumberOfIds())]
        if len(ii)<3:continue
        # Keep at most 400 points per line for a bounded browser artifact; preserve endpoints.
        ii=np.array(ii)[np.unique(np.linspace(0,len(ii)-1,min(400,len(ii))).astype(int))]
        paths.append({'points':rounded(pts[ii].ravel()),'speeds':rounded(np.linalg.norm(vel[ii],axis=1)/speed),'reason':'finite_volume_domain_or_integration_limit'})
    if len(paths)<10:raise RuntimeError('Too few streamlines could be traced in the solved field')
    plane=vtk.vtkPlane();plane.SetOrigin(*c);plane.SetNormal(0,0,1);cut=vtk.vtkCutter();cut.SetInputData(volume);cut.SetCutFunction(plane);cut.Update();edges=vtk.vtkExtractEdges();edges.SetInputConnection(cut.GetOutputPort());edges.Update();e=edges.GetOutput();ep=vtk_to_numpy(e.GetPoints().GetData());ids=vtk.vtkIdList();lines=e.GetLines();lines.InitTraversal();segments=[]
    while lines.GetNextCell(ids):
        if ids.GetNumberOfIds()==2:segments.extend([ep[ids.GetId(0)],ep[ids.GetId(1)]])
    # Actual mesh edges; bounded deterministic stride if the slice is large.
    seg=np.array(segments).reshape(-1,2,3);stride=max(1,int(np.ceil(len(seg)/20000)));seg=seg[::stride]
    forces=None
    pathsforce=sorted((case/'postProcessing/forces').glob('*/forces.dat'))
    if pathsforce:
        vals=[line for line in pathsforce[-1].read_text().splitlines() if line.strip() and not line.startswith('#')]
        if vals:
            nums=[float(s) for s in re.findall(r'[-+]?(?:\d*\.\d+|\d+\.?\d*)(?:[eE][-+]?\d+)?',vals[-1])]
            if len(nums)>=10:forces={'pressure_N':nums[1:4],'viscous_N':nums[4:7],'total_N':(np.array(nums[1:4])+nums[4:7]+nums[7:10]).tolist()}
    yp=np.asarray(byp);diag=meta['diagnostics'];diag.update(wallPressureTransfer={'method':'nearest actual body wall-face centre','rmsDistanceMetres':float(np.sqrt(np.mean(distance**2))),'maxDistanceMetres':float(max(distance))},yPlus={'min':float(min(yp)),'max':float(max(yp)),'mean':float(np.mean(yp)),'fraction30to300':float(np.mean((yp>=30)&(yp<=300)))} if len(yp) else None,forces=forces,streamlineIntegrator='VTK RK45 in interpolated finite-volume U; 1e-6 integration tolerance; max 400 exported points per streamline',volumeSlice={'plane':'z = body bounding-box centre','originalSegments':len(segments)//2,'exportStride':stride})
    return {'type':'result','engine':'rans','solver':'OpenFOAM v1912 simpleFoam / kOmegaSST','timestamp':datetime.datetime.now(datetime.timezone.utc).isoformat(),'mesh':geom,'params':meta['params'],'U':meta['U'],'box':meta['box'],'geometry':{'approximate':meta['geometryApproximate'],'model':meta['model'],'geometryVersion':2},'panels':len(fs),'volumeCells':int(volume.GetNumberOfCells()),'cp':rounded(cp),'speed':[0.0]*len(fs),'paths':paths,'volumeSlice':rounded(seg.ravel()),'diagnostics':diag,'converged':diag['converged'],'iterations':diag['iterations'],'seconds':diag['seconds'],'residual':max((diag['residuals'].get(k,1) for k in ['Ux','Uy','Uz'])),'stopped':0}
