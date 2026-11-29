"""OpenFOAM v1912 case generation. All user-controlled values are validated numerics."""
import json, math
from pathlib import Path
import numpy as np
import trimesh

HEADER='FoamFile\n{ version 2.0; format ascii; class dictionary; object %s; }\n'
def dictionary(path,body):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(HEADER%path.name+body+'\n')
def field(path,cls,dimensions,value,patches):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text('FoamFile { version 2.0; format ascii; class '+cls+'; object '+path.name+'; }\n'+f'dimensions {dimensions};\ninternalField uniform {value};\nboundaryField\n{{\n'+patches+'\n}\n')
def vector(v):return '('+' '.join(f'{x:.10g}' for x in v)+')'

def make_case(case, mesh, params):
    case=Path(case);case.mkdir(parents=True,exist_ok=True)
    v=np.array(mesh['vertices'],dtype=float).reshape(-1,3);f=np.array(mesh['indices'],dtype=int).reshape(-1,3)
    if len(f)>100000 or len(v)>300000 or not np.isfinite(v).all() or f.min()<0 or f.max()>=len(v):raise ValueError('Invalid surface mesh')
    tm=trimesh.Trimesh(vertices=v,faces=f,process=True);tm.fix_normals()
    if not tm.is_watertight or not tm.is_winding_consistent or not tm.is_volume:raise ValueError('STL must be a closed, consistently oriented volume')
    speed=float(params.get('speed',50));alpha=float(params.get('alpha',4));beta=float(params.get('beta',0));alt=float(params.get('altitude',0));iterations=int(params.get('iterations',500));quality=params.get('quality','preview')
    if not(.5<=speed<=100 and -15<=alpha<=15 and -15<=beta<=15 and 0<=alt<=11000 and 50<=iterations<=3000):raise ValueError('Parameters outside supported bounds')
    if quality not in ['preview','standard','fine']:raise ValueError('Unknown mesh quality')
    T=288.15-.0065*alt;p=101325*(T/288.15)**5.2558797;rho=p/(287.05287*T);mu=1.716e-5*(T/273.15)**1.5*(273.15+110.4)/(T+110.4);nu=mu/rho
    if speed/math.sqrt(1.4*287.05287*T)>=.3:raise ValueError('Incompressible RANS requires Mach < 0.30')
    a=math.radians(alpha);b=math.radians(beta);U=speed*np.array([math.cos(a)*math.cos(b),math.sin(b),math.sin(a)*math.cos(b)]);us=vector(U)
    lo,hi=tm.bounds;D=float(max(hi-lo));c=(hi+lo)/2
    if not .001<D<200:raise ValueError('Check mesh length units (metres required)')
    # Symmetric far field; large downstream wake region. Domain independence is not implied.
    xmin=lo[0]-3*D;xmax=hi[0]+6*D;ymin=c[1]-3*D;ymax=c[1]+3*D;zmin=c[2]-3*D;zmax=c[2]+3*D
    base,level,layers={'preview':(6,3,3),'standard':(9,4,6),'fine':(12,5,8)}[quality]
    h=D/base;nx=math.ceil((xmax-xmin)/h);ny=math.ceil((ymax-ymin)/h);nz=math.ceil((zmax-zmin)/h)
    verts=[(xmin,ymin,zmin),(xmax,ymin,zmin),(xmax,ymax,zmin),(xmin,ymax,zmin),(xmin,ymin,zmax),(xmax,ymin,zmax),(xmax,ymax,zmax),(xmin,ymax,zmax)]
    dictionary(case/'system/blockMeshDict',f'''scale 1;
vertices ( {' '.join(vector(x) for x in verts)} );
blocks (hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1));
edges ();
boundary
(
 inlet {{ type patch; faces ((0 4 7 3)); }}
 outlet {{ type patch; faces ((1 2 6 5)); }}
 farfield {{ type patch; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }}
);
mergePatchPairs ();''')
    (case/'constant/triSurface').mkdir(parents=True,exist_ok=True);tm.export(case/'constant/triSurface/body.stl')
    (case/'constant/geometry.json').write_text(json.dumps({'vertices':tm.vertices.ravel().tolist(),'indices':tm.faces.ravel().tolist()}))
    dictionary(case/'system/surfaceFeatureExtractDict','body.stl { extractionMethod extractFromSurface; extractFromSurfaceCoeffs { includedAngle 150; } writeObj no; }')
    loc=vector([xmin+D*.3,c[1],c[2]])
    first=min(.0002,D*1e-5)
    dictionary(case/'system/snappyHexMeshDict',f'''castellatedMesh true;
snap true;
addLayers true;
geometry {{ body.stl {{ type triSurfaceMesh; name body; }} }}
castellatedMeshControls
{{
 maxLocalCells 1000000; maxGlobalCells 2000000; minRefinementCells 0; maxLoadUnbalance 0.1; nCellsBetweenLevels 3;
 features ({{ file "body.eMesh"; level {level}; }});
 refinementSurfaces {{ body {{ level ({level} {level+1}); patchInfo {{ type wall; }} }} }}
 resolveFeatureAngle 30;
 refinementRegions {{ body {{ mode distance; levels (({D*.12} {level-1}) ({D*.3} {max(1,level-2)})); }} }}
 locationInMesh {loc}; allowFreeStandingZoneFaces true;
}}
snapControls {{ nSmoothPatch 5; tolerance 2.0; nSolveIter 50; nRelaxIter 8; nFeatureSnapIter 12; implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap false; }}
addLayersControls
{{
 relativeSizes true;
 layers {{ "body.*" {{ nSurfaceLayers {layers}; }} }}
 expansionRatio 1.2; firstLayerThickness 0.03; minThickness 0.005;
 nGrow 0; featureAngle 60; slipFeatureAngle 30;
 nRelaxIter 5; nSmoothSurfaceNormals 3; nSmoothNormals 5; nSmoothThickness 10;
 maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90;
 nBufferCellsNoExtrude 0; nLayerIter 40;
}}
meshQualityControls
{{
 maxNonOrtho 65; maxBoundarySkewness 3; maxInternalSkewness 3; maxConcave 80;
 minVol 1e-15; minTetQuality 1e-15; minArea -1; minTwist 0.02;
 minDeterminant 0.001; minFaceWeight 0.02; minVolRatio 0.01; minTriangleTwist -1;
 nSmoothScale 4; errorReduction 0.75;
 relaxed {{ maxNonOrtho 75; }}
}}
writeFlags (scalarLevels layerSets layerFields);
mergeTolerance 1e-6;''')
    dictionary(case/'system/meshQualityDict','maxNonOrtho 65; maxBoundarySkewness 3; maxInternalSkewness 3; maxConcave 80; minVol 1e-15; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.02; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75;')
    dictionary(case/'constant/transportProperties',f'transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] {nu:.12g};')
    dictionary(case/'constant/turbulenceProperties','simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }')
    dictionary(case/'system/fvSchemes','''ddtSchemes { default steadyState; }
gradSchemes { default cellLimited Gauss linear 1; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div(phi,k) bounded Gauss upwind; div(phi,omega) bounded Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist { method meshWave; }''')
    dictionary(case/'system/fvSolution','''solvers
{
 p { solver GAMG; tolerance 1e-7; relTol 0.05; smoother GaussSeidel; }
 "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.05; }
}
SIMPLE { nNonOrthogonalCorrectors 1; consistent yes; residualControl { p 1e-4; U 1e-5; k 1e-5; omega 1e-5; } }
relaxationFactors { fields { p 0.25; } equations { U 0.5; k 0.5; omega 0.5; } }''')
    dictionary(case/'system/controlDict',f'''application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {iterations}; deltaT 1;
writeControl timeStep; writeInterval {iterations}; purgeWrite 1; writeFormat ascii; writePrecision 10; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false;
functions
{{
 forces
 {{ type forces; libs ("libforces.so"); patches (body); rho rhoInf; rhoInf {rho}; pRef 0; CofR {vector(c)}; log true; writeControl timeStep; writeInterval 10; }}
 yPlus
 {{ type yPlus; libs ("libfieldFunctionObjects.so"); writeControl timeStep; writeInterval 50; log true; }}
}}''')
    field(case/'0/U','volVectorField','[0 1 -1 0 0 0 0]',us,f'inlet {{ type fixedValue; value uniform {us}; }}\noutlet {{ type inletOutlet; inletValue uniform {us}; value uniform {us}; }}\nfarfield {{ type freestream; freestreamValue uniform {us}; value uniform {us}; }}\nbody {{ type noSlip; }}')
    field(case/'0/p','volScalarField','[0 2 -2 0 0 0 0]','0','inlet { type zeroGradient; }\noutlet { type fixedValue; value uniform 0; }\nfarfield { type freestreamPressure; freestreamValue uniform 0; value uniform 0; }\nbody { type zeroGradient; }')
    I=float(params.get('turbulenceIntensity',.01));length=max(D*.007,.0001)
    if not .001<=I<=.15:raise ValueError('Turbulence intensity must be 0.001..0.15')
    k=1.5*(speed*I)**2;omega=math.sqrt(k)/(.09**.25*length)
    for name,value,dim,wall in [('k',k,'[0 2 -2 0 0 0 0]','kqRWallFunction'),('omega',omega,'[0 0 -1 0 0 0 0]','omegaWallFunction')]:
        field(case/f'0/{name}','volScalarField',dim,str(value),f'inlet {{ type fixedValue; value uniform {value}; }}\noutlet {{ type inletOutlet; inletValue uniform {value}; value uniform {value}; }}\nfarfield {{ type freestream; freestreamValue uniform {value}; value uniform {value}; }}\nbody {{ type {wall}; value uniform {value}; }}')
    field(case/'0/nut','volScalarField','[0 2 -1 0 0 0 0]','0','inlet { type calculated; value uniform 0; }\noutlet { type calculated; value uniform 0; }\nfarfield { type calculated; value uniform 0; }\nbody { type nutkWallFunction; value uniform 0; }')
    meta={'params':{'speed':speed,'alpha':alpha,'beta':beta,'altitude':alt,'quality':quality,'iterations':iterations,'turbulenceIntensity':I,'air':{'rho':rho,'mu':mu,'a':math.sqrt(1.4*287.05287*T),'T':T,'p':p}},'U':(U/speed).tolist(),'box':{'lo':lo.tolist(),'hi':hi.tolist(),'size':(hi-lo).tolist(),'center':c.tolist()},'domain':{'lo':[xmin,ymin,zmin],'hi':[xmax,ymax,zmax]},'targetFirstLayerRelativeToCellSize':.03,'requestedLayers':layers,'baseCells':[nx,ny,nz],'surfaceRefinement':[level,level+1],'geometryApproximate':bool(params.get('geometryApproximate',True)),'model':params.get('model','custom')}
    (case/'case-meta.json').write_text(json.dumps(meta,indent=2));(case/'case.foam').touch()
    return meta
