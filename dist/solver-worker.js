import {prepareMesh,panels,assemble,gmres,velocity,kernel,norm,sub,add,mul,dot,cross,unit,segmentHit,checkIntersections,sphereMesh,icoSphere} from './math.js';
const send=(stage,fraction,detail='')=>postMessage({type:'progress',stage,fraction,detail});
const surfaceData=(ts,sigma,U)=>{
 const speed=[],cp=[];let bc=0,area=0,flux=0,hold=0,hs=0,hmax=0;
 for(let i=0;i<ts.length;i++){const t=ts[i],v=velocity(t.c,ts,sigma,U,i),vn=dot(v,t.n);speed.push(norm(v));cp.push(1-dot(v,v));bc+=vn*vn*t.area;area+=t.area;flux+=sigma[i]*t.area;
  // Independent collocation-free surface samples: three barycentric points per panel.
  for(let k=0;k<3;k++){const p=add(mul(t.p[k],.6),mul(add(t.p[(k+1)%3],t.p[(k+2)%3]),.2));const w=velocity(p,ts,sigma,U,i),err=Math.abs(dot(w,t.n));hold+=err*err*t.area/3;hs+=t.area/3;hmax=Math.max(hmax,err);}
 }
 return {speed,cp,bcRms:Math.sqrt(bc/area),holdoutRms:Math.sqrt(hold/hs),holdoutMax:hmax,netSource:flux/area};
};
function streamlines(ts,sigma,U,box,count){
 const D=Math.max(...box.size),radius=norm(box.size)/2,center=box.center,extent=radius+D*.6;
 const e1=unit(Math.abs(U[2])<.9?cross(U,[0,0,1]):cross(U,[0,1,0])),e2=unit(cross(U,e1));
 const boxes=ts.map(t=>{const lo=[0,1,2].map(k=>Math.min(...t.p.map(p=>p[k]))),hi=[0,1,2].map(k=>Math.max(...t.p.map(p=>p[k])));return {lo,hi};});
 const hits=(a,b)=>{const lo=a.map((v,k)=>Math.min(v,b[k])),hi=a.map((v,k)=>Math.max(v,b[k]));for(let j=0;j<ts.length;j++){const q=boxes[j];if(lo.some((v,k)=>v>q.hi[k]||hi[k]<q.lo[k]))continue;if(segmentHit(a,b,ts[j]))return true;}return false;};
 const paths=[];let stopped=0,steps=0;const ny=Math.ceil(Math.sqrt(count*2)),nz=Math.ceil(count/ny),ds=D*.022;
 const lateral=box.size[1]*.62+D*.06,vertical=Math.max(box.size[2]*.85,D*.065);
 for(let j=0;j<nz;j++)for(let i=0;i<ny;i++){
  if(paths.length>=count)break;
  let p=add(add(add(center,mul(U,-extent)),mul(e1,(2*(i+.5)/ny-1)*lateral)),mul(e2,(2*(j+.5)/nz-1)*vertical));
  const points=[],speeds=[];let reason='alan_siniri';
  for(let k=0;k<220;k++){
   const v=velocity(p,ts,sigma,U),s=norm(v);if(!Number.isFinite(s)||s<1e-5){reason='durma_noktasi';break;}points.push(...p);speeds.push(s);
   const dt=ds/s,mid=add(p,mul(v,dt*.5)),vm=velocity(mid,ts,sigma,U),q=add(p,mul(vm,dt));steps++;
   if(hits(p,q)){reason='yuzeye_ulasti';stopped++;break;}
   if(norm(sub(q,center))>D*4){reason='alan_siniri';break;}p=q;
   if(dot(sub(p,center),U)>extent)break;
   if(k===219)reason='adim_siniri';
  }
  if(points.length>6)paths.push({points,speeds,reason});
  if(paths.length%4===0)send('Akım çizgileri',.62+.37*paths.length/count,`${paths.length} / ${count}`);
 }
 return {paths,stopped,steps,integrator:'Explicit midpoint RK2; fixed arc step D×0.022; exact triangle field; intersection stop; 220 steps maximum.'};
}
function solve(input,params){
 const start=performance.now();send('Geometri kontrolü',.01);
 const mesh=prepareMesh(input),ts=panels(mesh);if(ts.length>6000)throw Error('Çözücü sınırı 6.000 panel. Daha düşük çözünürlük seçin veya ağı sadeleştirin.');
 checkIntersections(mesh,ts);send('Etki matrisi',.04,`${ts.length} × ${ts.length}`);
 const a=params.alpha*Math.PI/180,b=params.beta*Math.PI/180,U=[Math.cos(a)*Math.cos(b),Math.sin(b),Math.sin(a)*Math.cos(b)];
 const sys=assemble(ts,U,f=>send('Etki matrisi',.04+.2*f));
 send('GMRES çözümü',.25);const sol=gmres(sys.A,sys.b,1e-9,280,40,p=>{if(p.iterations%5===0)send('GMRES çözümü',.25+Math.min(.1,p.iterations*.001),`${p.iterations} iterasyon · ${p.residual.toExponential(2)}`);});
 if(!sol.converged)throw Error(`Çözüm yakınsamadı (artık ${sol.residual.toExponential(2)}). Sonuç yayımlanmadı. Ağı iyileştirin.`);
 send('Bağımsız yüzey kontrolü',.38);const surf=surfaceData(ts,sol.sigma,U);
 send('Akım çizgileri',.62);const lines=streamlines(ts,sol.sigma,U,mesh.box,params.lines);
 return {type:'result',mesh:{vertices:mesh.vertices,indices:mesh.indices},U,params,sigma:Array.from(sol.sigma),...surf,...lines,iterations:sol.iterations,residual:sol.residual,converged:sol.converged,seconds:(performance.now()-start)/1000,panels:ts.length,components:mesh.components,volume:mesh.volume,area:ts.reduce((s,t)=>s+t.area,0),box:mesh.box};
}
function validate(){
 const levels=[];
 for(const n of [0,1,2,3,4]){
  send('Küre doğrulaması',.05+n*.21,`${20*4**n} panel`);
  const mesh=prepareMesh(icoSphere(n)),ts=panels(mesh),sys=assemble(ts,[1,0,0]),sol=gmres(sys.A,sys.b),errors=[],cpErrors=[];
  for(let i=0;i<24;i++){const th=Math.PI*(i+.5)/24,p=[1.5*Math.cos(th),1.5*Math.sin(th),0],r=norm(p),exact=p.map((v,k)=>(k===0?1+1/(2*r**3):0)-1.5*p[0]*v/r**5),v=velocity(p,ts,sol.sigma,[1,0,0]);errors.push(norm(sub(v,exact)));cpErrors.push(Math.abs((1-dot(v,v))-(1-dot(exact,exact))));}
  levels.push({panels:ts.length,residual:sol.residual,velocityRms:Math.sqrt(errors.reduce((s,x)=>s+x*x,0)/errors.length),velocityMax:Math.max(...errors),cpRms:Math.sqrt(cpErrors.reduce((s,x)=>s+x*x,0)/cpErrors.length)});
 }
 return {type:'validation',levels,meshFamily:'Nested uniform icosahedron refinements: 20, 80, 320, 1280, 5120 triangles',at:'r/R=1.5, 24 meridional samples',reference:'u/U = ex(1+R³/(2r³)) − 3R³x rvec/(2r⁵)',coarseMeshNote:'Coarse-grid error is not monotonic; geometric and discretization errors can cancel. Convergence criterion uses the final two refinements.',passed:levels.every(x=>x.residual<1e-8)&&levels[4].velocityRms<levels[3].velocityRms&&levels[3].velocityRms<levels[2].velocityRms&&levels[4].velocityRms<.02};
}
self.onmessage=e=>{try{const d=e.data;postMessage(d.type==='validate'?validate():solve(d.mesh,d.params));}catch(e){postMessage({type:'error',message:e.message||String(e)});}};
