import assert from 'node:assert/strict';
import {prepareMesh,panels,kernel,assemble,gmres,velocity,sphereMesh,norm,sub,dot} from '../dist/math.js';
const m=prepareMesh(sphereMesh(12,24)),ts=panels(m);
const sys=assemble(ts,[1,0,0]),s=gmres(sys.A,sys.b);
console.log({panels:ts.length,residual:s.residual,iterations:s.iterations});
for(const p of [[2,0,0],[0,2,0],[1.5,1.5,0]]) {
 const r=norm(p),analytic=p.map((v,i)=>(i===0?1+1/(2*r**3):0)-1.5*p[0]*v/r**5);
 const actual=velocity(p,ts,s.sigma,[1,0,0]);console.log({p,actual,analytic,error:norm(sub(actual,analytic))});assert(norm(sub(actual,analytic))<.025);
}
assert(s.converged);
console.log('PASS: sphere analytic exterior velocity');
// Kernel check independent of boundary assembly: numerical triangle quadrature.
const tri=panels(prepareMesh({vertices:[0,0,0,1,0,0,0,1,0,0,0,1],indices:[0,2,1,0,1,3,0,3,2,1,2,3]}))[0];
const probe=[1.3,-.4,.8],exact=kernel(...probe,tri);let quad=[0,0,0],N=180;
for(let i=0;i<N;i++)for(let j=0;j<N-i;j++){
 for(const [a,b] of [[(i+1/3)/N,(j+1/3)/N],...(j<N-i-1?[[(i+2/3)/N,(j+2/3)/N]]:[])]){
  const p=tri.p[0].map((v,k)=>v+a*(tri.p[1][k]-v)+b*(tri.p[2][k]-v)),r=sub(probe,p),f=tri.area/(N*N)/(4*Math.PI*norm(r)**3);quad=quad.map((v,k)=>v+r[k]*f);
 }
}
assert(norm(sub(exact,quad))<1e-6);console.log('PASS: analytic triangle kernel vs independent quadrature');
// Outward orientation and closed manifold rejection.
const reversed={vertices:m.vertices,indices:[]};for(let i=0;i<m.indices.length;i+=3)reversed.indices.push(m.indices[i],m.indices[i+2],m.indices[i+1]);
assert(Math.abs(prepareMesh(reversed).volume-m.volume)<1e-10);
assert.throws(()=>prepareMesh({vertices:m.vertices,indices:m.indices.slice(3)}),/Kapalı manifold/);
console.log('PASS: orientation repair and open-surface rejection');
// Scale and translation invariance: no hidden length-unit dependency.
const scaled=prepareMesh({vertices:m.vertices.map((x,i)=>x*7+[20,-50,8][i%3]),indices:m.indices}),st=panels(scaled),as=assemble(st,[1,0,0]),ss=gmres(as.A,as.b),base=velocity([2,1,0],ts,s.sigma,[1,0,0]),transform=velocity([34,-43,8],st,ss.sigma,[1,0,0]);
assert(norm(sub(base,transform))<1e-7);console.log('PASS: scale/translation invariance');
// Rigid rotation invariance, including oblique freestream.
const theta=.37,rot=p=>[p[0]*Math.cos(theta)-p[1]*Math.sin(theta),p[0]*Math.sin(theta)+p[1]*Math.cos(theta),p[2]];
const rv=[];for(let i=0;i<m.vertices.length;i+=3)rv.push(...rot(m.vertices.slice(i,i+3)));
const rt=panels(prepareMesh({vertices:rv,indices:m.indices})),au=assemble(rt,rot([1,0,0])),su=gmres(au.A,au.b),vu=velocity(rot([2,1,0]),rt,su.sigma,rot([1,0,0]));
assert(norm(sub(vu,rot(base)))<1e-7);console.log('PASS: rigid rotation invariance');
