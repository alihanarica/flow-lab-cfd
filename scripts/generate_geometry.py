"""Original photo-informed clean-airframe reconstructions, NOT manufacturer CAD.
All dimensions metres. x downstream, y lateral, z up. No weapons or landing gear.
"""
import json, math
from pathlib import Path
import numpy as np
import trimesh
import manifold3d as md
ROOT=Path(__file__).resolve().parents[1]

def solid(v,f):
    t=trimesh.Trimesh(vertices=v,faces=f,process=True);t.fix_normals()
    if not t.is_watertight:raise ValueError('Unclosed component')
    m=md.Manifold(md.Mesh(np.array(t.vertices,dtype=np.float32),np.array(t.faces,dtype=np.uint32)))
    if m.is_empty():raise ValueError(str(m.status()))
    return m

def loft(rings, n=32, chine=False):
    v=[];f=[]
    # rings = x, half-width, half-height, vertical centre
    for x,ry,rz,zc in rings:
        for j in range(n):
            th=2*np.pi*j/n
            y=ry*np.cos(th);z=rz*np.sin(th)
            if chine: z=rz*np.sign(np.sin(th))*abs(np.sin(th))**.72
            v.append([x,y,z+zc])
    for i in range(len(rings)-1):
        for j in range(n):
            a=i*n+j;b=i*n+(j+1)%n;c=a+n;d=b+n;f.extend([[a,b,c],[b,d,c]])
    for end,sgn in [(0,-1),(len(rings)-1,1)]:
        k=len(v);v.append([rings[end][0],0,rings[end][3]])
        for j in range(n):f.append([k,end*n+j,end*n+(j+1)%n])
    return solid(v,f)

def wing(stations, thickness=.12, n=16):
    # each station is leading-edge xyz + chord. Profile planes span along x.
    v=[];f=[]
    direction=np.array(stations[-1][:3])-stations[0][:3];direction[0]=0
    normal=np.cross([1,0,0],direction);normal=normal/np.linalg.norm(normal)
    ts=(1-np.cos(np.linspace(0,np.pi,n+1)))/2
    contour=[(q,1) for q in ts]+[(q,-1) for q in ts[-2:0:-1]]
    for x,y,z,c in stations:
        for q,sgn in contour:
            h=5*thickness*c*(.2969*np.sqrt(q)-.126*q-.3516*q*q+.2843*q**3-.1036*q**4)
            # Shared leading/trailing nodes have zero thickness; closed section.
            v.append(np.array([x+c*q,y,z])+normal*(h*sgn))
    nc=len(contour)
    for i in range(len(stations)-1):
        for j in range(nc):
            a=i*nc+j;b=i*nc+(j+1)%nc;c=a+nc;d=b+nc;f.extend([[a,b,c],[b,d,c]])
    for k in [0,len(stations)-1]:
        p=len(v);v.append(np.mean(v[k*nc:(k+1)*nc],axis=0))
        for j in range(nc):f.append([p,k*nc+j,k*nc+(j+1)%nc])
    return solid(v,f)

def translated(m,xyz):return m.translate(xyz)
def ellipse(cx,cy,cz,rx,ry,rz):return md.Manifold.sphere(1,32).scale([rx,ry,rz]).translate([cx,cy,cz])

def build(kind):
    parts=[]
    if kind=='tb3':
        L=8.35;B=14
        parts=[loft([[-4.175,.012,.012,0],[-3.8,.26,.20,.02],[-3.2,.50,.37,.10],[-2.4,.56,.55,.19],[-1.3,.57,.60,.20],[-.2,.48,.43,.12],[.7,.34,.32,.1],[1.5,.24,.24,.13],[2.0,.14,.17,.15]])]
        parts.append(ellipse(-2.9,0,-.4,.35,.28,.30))
        for s in [-1,1]:
            parts.append(wing([[-1.45,0,-.08,1.8],[-1.36,s*2.2,-.04,1.6],[-1.1,s*5.4,.12,1.2],[-.90,s*7,.30,.65]],.12))
            boom=loft([[-.4,.14,.13,0],[.3,.12,.12,0],[2.5,.08,.08,0],[4.175,.035,.045,0]],16).translate([0,s*1.28,-.02])
            parts.append(boom)
            # True inverted-V configuration: outboard lower roots, central upper apex.
            parts.append(wing([[2.78,s*1.29,0,1.15],[3.05,-s*.08,1.66,.72]],.10,12))
        parts.append(ellipse(2.0,0,.16,.28,.16,.16))
    elif kind=='akinci':
        L=12.2;B=20
        parts=[loft([[-6.1,.01,.015,.02],[-5.5,.46,.38,.20],[-4.7,.82,.68,.38],[-3.5,.87,.82,.43],[-1.6,.79,.78,.35],[.3,.60,.63,.23],[2.4,.38,.44,.17],[4.4,.22,.29,.16],[6.1,.04,.07,.14]])]
        for s in [-1,1]:
            parts.append(wing([[-2.0,0,.34,2.55],[-1.87,s*3.5,.44,2.2],[-1.63,s*7.8,.8,1.25],[-1.35,s*9.3,1.05,.82],[-.95,s*10,1.45,.45]],.13))
            parts.append(loft([[-3.18,.12,.12,.36],[-2.85,.45,.42,.38],[-1.9,.46,.46,.35],[-.3,.29,.30,.27],[.55,.12,.13,.30]],24).translate([0,s*3.25,0]))
            parts.append(ellipse(-3.22,s*3.25,.38,.30,.16,.16))
            parts.append(wing([[3.6,0,.12,1.9],[4.05,s*3.45,.22,.65]],.10,12))
        parts.append(wing([[3.55,0,.22,2.35],[4.5,0,2.8,.85]],.10,14))
        parts.append(ellipse(-3.7,0,-.46,.37,.30,.32))
    else:
        L=14.5;B=10
        parts=[loft([[-7.25,.01,.012,.06],[-6.3,.30,.24,.12],[-5.3,.70,.43,.18],[-4.1,.98,.58,.25],[-2.5,1.22,.74,.31],[0,1.14,.83,.32],[2.1,.92,.76,.27],[4.2,.75,.68,.18],[6.45,.55,.52,.09],[7.25,.44,.44,.05]],32,True)]
        parts.append(ellipse(-3.9,0,.63,1.15,.49,.49))
        for s in [-1,1]:
            parts.append(wing([[-2.4,0,.06,7.0],[.85,s*5,.16,1.17]],.075,20))
            parts.append(wing([[-5.1,s*.65,.18,1.85],[-3.95,s*2.15,.23,.52]],.09,12))
            parts.append(wing([[3.65,s*.56,.55,2.45],[4.85,s*1.55,2.72,.94]],.085,14))
            parts.append(ellipse(-2.9,s*.82,-.12,1.55,.43,.45))
        # Closed exhaust fairing; no jet or inlet mass-flow boundary.
    union=md.Manifold.batch_boolean(parts,md.OpType.Add).simplify(.0005)
    if union.is_empty():raise ValueError(str(union.status()))
    # All intersecting components are boolean-unioned. A genuine disconnected component is rejected.
    comps=union.decompose()
    if len(comps)!=1:raise ValueError(f'{kind}: {len(comps)} disconnected solids')
    return union,L,B

if __name__=='__main__':
    for kind in ['tb3','akinci','kizilelma']:
        model,L,B=build(kind)
        full=model.to_mesh64();tm=trimesh.Trimesh(vertices=full.vert_properties[:,:3],faces=full.tri_verts,process=True)
        if not tm.is_watertight:raise ValueError('Not watertight')
        tm.export(ROOT/f'assets/geometry/{kind}.stl')
        fullmeta={'name':{'tb3':'Bayraktar TB3','akinci':'Bayraktar Akıncı','kizilelma':'Bayraktar Kızılelma'}[kind],'vertices':tm.vertices.ravel().tolist(),'indices':tm.faces.ravel().tolist(),'length':L,'span':B,'approximate':True,'geometryVersion':2,'construction':'Original multi-part photo-informed Boolean-unioned clean airframe. Generic symmetric NACA sections; spinners, booms and nacelles included; rotor blades/gear omitted. Not manufacturer CAD.','simplificationToleranceMetres':.0005}
        (ROOT/f'dist/models/{kind}-full.json').write_text(json.dumps(fullmeta,separators=(',',':')))
        for target in [800,1600,2600]:
            # Manifold's error bounded simplification preserves valid solid topology.
            lo=0;hi=.15
            for _ in range(22):
                eps=(lo+hi)/2;m=model.simplify(eps)
                if m.num_tri()>target:lo=eps
                else:hi=eps
            m=model.simplify(hi);raw=m.to_mesh64();v=np.asarray(raw.vert_properties[:,:3]);f=np.asarray(raw.tri_verts)
            # Preserve full geometry when a budget would erase narrow topology. The viscous engine has no 2800 surface-panel cap.
            meta={'name':{'tb3':'Bayraktar TB3','akinci':'Bayraktar Akıncı','kizilelma':'Bayraktar Kızılelma'}[kind],'vertices':v.ravel().tolist(),'indices':f.ravel().tolist(),'length':L,'span':B,'approximate':True,'geometryVersion':2,'construction':'Original multi-part photo-informed reconstruction, Boolean union; generic NACA symmetric sections; not manufacturer CAD; clean airframe; propeller blades/gear and propulsion forcing omitted.','simplificationToleranceMetres':hi,'source':'https://baykartech.com/en/uav/bayraktar-'+kind+'/'}
            crosses=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]])
            if np.min(np.linalg.norm(crosses,axis=1))<np.max(np.ptp(v,axis=0))**2*1e-12:
                meta={**fullmeta,'requestedPanelBudget':target,'budgetExceededToPreserveGeometry':True}
            (ROOT/f'dist/models/{kind}-{target}.json').write_text(json.dumps(meta,separators=(',',':')))
            print(kind,'tier',target,'triangles',len(f),'full',len(tm.faces),'tolerance_m',hi,flush=True)
