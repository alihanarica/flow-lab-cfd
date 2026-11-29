// Float64 geometry and analytic constant-source triangle kernel. No display dependencies.
export const add=(a,b)=>a.map((v,i)=>v+b[i]);
export const sub=(a,b)=>a.map((v,i)=>v-b[i]);
export const mul=(a,s)=>a.map(v=>v*s);
export const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
export const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
export const norm=a=>Math.hypot(...a);
export const unit=a=>mul(a,1/norm(a));
export function bounds(v){const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];for(let i=0;i<v.length;i++) {lo[i%3]=Math.min(lo[i%3],v[i]);hi[i%3]=Math.max(hi[i%3],v[i]);}return {lo,hi,size:sub(hi,lo),center:mul(add(lo,hi),.5)};}
export function weld(triangles,tol){
 const b=bounds(triangles);tol=tol??Math.max(...b.size)*1e-7;
 if(!(tol>0)||!triangles.every(Number.isFinite))throw Error('Geçersiz veya sıfır boyutlu geometri.');
 const map=new Map(),v=[],f=[];
 for(let i=0;i<triangles.length;i+=3){const p=triangles.slice(i,i+3),key=p.map(x=>Math.round(x/tol)).join(',');if(!map.has(key)){map.set(key,v.length/3);v.push(...p);}f.push(map.get(key));}
 return {vertices:v,indices:f};
}
export function parseSTL(buffer){
 if(buffer.byteLength>25*1024*1024)throw Error('STL dosyası en fazla 25 MB olabilir.');
 const d=new DataView(buffer);let out=[];
 if(buffer.byteLength>=84&&d.getUint32(80,true)>0&&84+50*d.getUint32(80,true)<=buffer.byteLength){const n=d.getUint32(80,true);if(n>100000)throw Error('En fazla 100.000 giriş üçgeni destekleniyor.');for(let i=0;i<n;i++)for(let k=0;k<9;k++)out.push(d.getFloat32(84+50*i+12+k*4,true));}
 else {const s=new TextDecoder().decode(buffer),re=/vertex\s+([+-]?[\d.eE+-]+)\s+([+-]?[\d.eE+-]+)\s+([+-]?[\d.eE+-]+)/g;let m;while((m=re.exec(s))){out.push(+m[1],+m[2],+m[3]);if(out.length>900000)throw Error('En fazla 100.000 giriş üçgeni destekleniyor.');}}
 if(!out.length||out.length%9)throw Error('Geçerli bir ASCII veya binary STL bulunamadı.');return weld(out);
}
export function prepareMesh(input){
 let vertices=Array.from(input.vertices),indices=Array.from(input.indices);
 if(!vertices.length||vertices.length%3||indices.length%3||!vertices.every(Number.isFinite)||indices.some(i=>!Number.isInteger(i)||i<0||i>=vertices.length/3))throw Error('Geçersiz üçgen ağı.');
 const used=new Map(),compact=[];indices=indices.map(i=>{if(!used.has(i)){used.set(i,compact.length/3);compact.push(vertices[3*i],vertices[3*i+1],vertices[3*i+2]);}return used.get(i);});vertices=compact;
 const b=bounds(vertices),scale=Math.max(...b.size);if(!(scale>0))throw Error('Geometri boyutu sıfır.');
 const edges=new Map(),adj=Array.from({length:indices.length/3},()=>[]);
 for(let i=0;i<indices.length;i+=3){const f=indices.slice(i,i+3);const a=f.map(k=>vertices.slice(k*3,k*3+3));if(norm(cross(sub(a[1],a[0]),sub(a[2],a[0])))<scale*scale*1e-12)throw Error('Sıfır alanlı üçgen var. Ağı onarın.');for(let j=0;j<3;j++){let u=f[j],v=f[(j+1)%3],key=Math.min(u,v)+','+Math.max(u,v);if(!edges.has(key))edges.set(key,[]);edges.get(key).push([i/3,u<v?1:-1]);}}
 let open=0,nonmanifold=0;for(const e of edges.values()){if(e.length===1)open++;if(e.length>2)nonmanifold++;if(e.length===2){adj[e[0][0]].push([e[1][0],e[0][1]===e[1][1]]);adj[e[1][0]].push([e[0][0],e[0][1]===e[1][1]]);}}
 if(open||nonmanifold)throw Error(`Kapalı manifold ağ gerekli: ${open} açık, ${nonmanifold} çoklu kenar. Otomatik delik kapatma uygulanmadı.`);
 const flip=new Int8Array(adj.length).fill(-1),components=[];
 for(let i=0;i<adj.length;i++)if(flip[i]===-1){const q=[i];flip[i]=0;for(let k=0;k<q.length;k++)for(const [j,diff] of adj[q[k]]){const f=flip[q[k]]^(diff?1:0);if(flip[j]===-1){flip[j]=f;q.push(j);}else if(flip[j]!==f)throw Error('Yüzey yönlendirilemiyor.');}components.push(q);}
 for(let i=0;i<flip.length;i++)if(flip[i])[indices[i*3+1],indices[i*3+2]]=[indices[i*3+2],indices[i*3+1]];
 let volume=0;
 for(const comp of components){let vol=0;for(const i of comp){const p=indices.slice(3*i,3*i+3).map(k=>sub(vertices.slice(3*k,3*k+3),b.center));vol+=dot(p[0],cross(p[1],p[2]))/6;}if(Math.abs(vol)<scale**3*1e-12)throw Error('Hacmi sıfır olan kapalı bileşen.');if(vol<0)for(const i of comp)[indices[3*i+1],indices[3*i+2]]=[indices[3*i+2],indices[3*i+1]];volume+=Math.abs(vol);}
 return {vertices,indices,box:b,volume,components:components.length,componentFaces:components};
}
export function panels(mesh){const out=[];for(let i=0;i<mesh.indices.length;i+=3){const p=mesh.indices.slice(i,i+3).map(k=>mesh.vertices.slice(k*3,k*3+3)),cr=cross(sub(p[1],p[0]),sub(p[2],p[0])),area=norm(cr)/2,n=unit(cr),c=mul(add(add(p[0],p[1]),p[2]),1/3);const edges=p.map((a,j)=>{const e=sub(p[(j+1)%3],a),len=norm(e);return {len,m:mul(cross(e,n),1/len)};});out.push({p,n,c,area,edges});}return out;}
// Integral (P-Q)/|P-Q|^3 over a planar triangle, divided by 4 pi.
// Tangential part: edge-log integrals. Normal part: oriented solid angle.
export function kernel(x,y,z,t,self=false){
 const p=t.p,a=[p[0][0]-x,p[0][1]-y,p[0][2]-z],b=[p[1][0]-x,p[1][1]-y,p[1][2]-z],c=[p[2][0]-x,p[2][1]-y,p[2][2]-z];
 const ra=Math.hypot(...a),rb=Math.hypot(...b),rc=Math.hypot(...c),r=[ra,rb,rc];
 let vx=0,vy=0,vz=0;
 for(let k=0;k<3;k++){const e=t.edges[k],s=r[k]+r[(k+1)%3],l=Math.log((s+e.len)/Math.max(s-e.len,1e-30));vx+=e.m[0]*l;vy+=e.m[1]*l;vz+=e.m[2]*l;}
 const det=dot(a,cross(b,c)),den=ra*rb*rc+dot(a,b)*rc+dot(b,c)*ra+dot(c,a)*rb;
 const omega=self?2*Math.PI:-2*Math.atan2(det,den);
 const f=1/(4*Math.PI);return [(vx+t.n[0]*omega)*f,(vy+t.n[1]*omega)*f,(vz+t.n[2]*omega)*f];
}
export function velocity(p,ts,sigma,U,self=-1){const v=U.slice();for(let j=0;j<ts.length;j++){const w=kernel(...p,ts[j],j===self),s=sigma[j];v[0]+=s*w[0];v[1]+=s*w[1];v[2]+=s*w[2];}return v;}
export function assemble(ts,U,progress=()=>{}){const n=ts.length,A=new Float64Array(n*n),b=new Float64Array(n);for(let i=0;i<n;i++){const t=ts[i];b[i]=-dot(U,t.n);for(let j=0;j<n;j++)A[i*n+j]=i===j?.5:dot(kernel(...t.c,ts[j]),t.n);if(i%100===0)progress(i/n);}return {A,b};}
const dotN=(a,b)=>{let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s;};
const lenN=a=>Math.sqrt(dotN(a,a));
function matvec(A,x){const n=x.length,y=new Float64Array(n);for(let i=0;i<n;i++){let s=0;for(let j=0;j<n;j++)s+=A[i*n+j]*x[j];y[i]=s;}return y;}
export function gmres(A,b,tol=1e-9,maxIter=240,restart=35,progress=()=>{}){
 const n=b.length,x=new Float64Array(n),bn=lenN(b)||1;let iterations=0,residual=Infinity;
 while(iterations<maxIter){const Ax=matvec(A,x),r=b.map((v,i)=>v-Ax[i]),beta=lenN(r);residual=beta/bn;if(residual<tol)break;
  const V=[r.map(v=>v/beta)],H=Array.from({length:restart+1},()=>new Float64Array(restart)),cs=new Float64Array(restart),sn=new Float64Array(restart),g=new Float64Array(restart+1);g[0]=beta;let k=0;
  for(;k<restart&&iterations<maxIter;k++){const w=matvec(A,V[k]);for(let pass=0;pass<2;pass++)for(let j=0;j<=k;j++){const h=dotN(w,V[j]);H[j][k]+=h;for(let t=0;t<n;t++)w[t]-=h*V[j][t];}H[k+1][k]=lenN(w);V.push(H[k+1][k]>1e-15?w.map(v=>v/H[k+1][k]):new Float64Array(n));
   for(let j=0;j<k;j++){const h=cs[j]*H[j][k]+sn[j]*H[j+1][k];H[j+1][k]=-sn[j]*H[j][k]+cs[j]*H[j+1][k];H[j][k]=h;}
   const d=Math.hypot(H[k][k],H[k+1][k]);if(d<1e-30)throw Error('Tekil etki matrisi. Geometriyi kontrol edin.');cs[k]=H[k][k]/d;sn[k]=H[k+1][k]/d;H[k][k]=d;H[k+1][k]=0;g[k+1]=-sn[k]*g[k];g[k]*=cs[k];iterations++;residual=Math.abs(g[k+1])/bn;progress({iterations,residual});if(residual<tol){k++;break;}
  }
  const y=new Float64Array(k);for(let i=k-1;i>=0;i--){let s=g[i];for(let j=i+1;j<k;j++)s-=H[i][j]*y[j];y[i]=s/H[i][i];}for(let i=0;i<k;i++)for(let j=0;j<n;j++)x[j]+=V[i][j]*y[i];
 }
 const ax=matvec(A,x);residual=lenN(b.map((v,i)=>v-ax[i]))/bn;return {sigma:x,iterations,residual,converged:residual<tol};
}
export function segmentHit(a,b,t){const d=sub(b,a),e1=sub(t.p[1],t.p[0]),e2=sub(t.p[2],t.p[0]),h=cross(d,e2),det=dot(e1,h);if(Math.abs(det)<1e-13)return false;const s=sub(a,t.p[0]),u=dot(s,h)/det;if(u<-1e-9||u>1+1e-9)return false;const q=cross(s,e1),v=dot(d,q)/det;if(v<-1e-9||u+v>1+1e-9)return false;const f=dot(e2,q)/det;return f>1e-7&&f<1-1e-7;}
export function checkIntersections(mesh,ts){
 const boxes=ts.map(t=>bounds(t.p.flat()));let tests=0;
 for(let i=0;i<ts.length;i++)for(let j=i+1;j<ts.length;j++){
  if(boxes[i].lo.some((x,k)=>x>boxes[j].hi[k]||boxes[i].hi[k]<boxes[j].lo[k]))continue;
  const ids=mesh.indices.slice(i*3,i*3+3),jds=mesh.indices.slice(j*3,j*3+3);if(ids.some(k=>jds.includes(k)))continue;tests++;
  for(let k=0;k<3;k++)if(segmentHit(ts[i].p[k],ts[i].p[(k+1)%3],ts[j])||segmentHit(ts[j].p[k],ts[j].p[(k+1)%3],ts[i]))throw Error('Yüzeyler birbiriyle kesişiyor. Boolean union ile ağı onarın.');
 }
 // Internal closed shells are not valid separate exterior flow boundaries.
 if(mesh.components>1){for(let a=0;a<mesh.componentFaces.length;a++)for(let b=0;b<mesh.componentFaces.length;b++)if(a!==b){const p=ts[mesh.componentFaces[a][0]].c;let omega=0;for(const j of mesh.componentFaces[b]){const t=ts[j],A=sub(t.p[0],p),B=sub(t.p[1],p),C=sub(t.p[2],p);omega+=2*Math.atan2(dot(A,cross(B,C)),norm(A)*norm(B)*norm(C)+dot(A,B)*norm(C)+dot(B,C)*norm(A)+dot(C,A)*norm(B));}if(Math.abs(omega)>2*Math.PI)throw Error('İç içe kapalı kabuklar var. Yalnızca dış yüzeyi bırakın.');}}
 return tests;
}
export function sphereMesh(nlat=12,nlon=24){const vertices=[-1,0,0],indices=[];for(let i=1;i<nlat;i++){const x=-Math.cos(i*Math.PI/nlat),r=Math.sin(i*Math.PI/nlat);for(let j=0;j<nlon;j++)vertices.push(x,r*Math.cos(j*2*Math.PI/nlon),r*Math.sin(j*2*Math.PI/nlon));}const end=vertices.length/3;vertices.push(1,0,0);for(let j=0;j<nlon;j++)indices.push(0,1+j,1+(j+1)%nlon);for(let i=0;i<nlat-2;i++)for(let j=0;j<nlon;j++){const a=1+i*nlon+j,b=1+i*nlon+(j+1)%nlon,c=a+nlon,d=b+nlon;indices.push(a,c,b,b,c,d);}for(let j=0;j<nlon;j++)indices.push(end,1+(nlat-2)*nlon+(j+1)%nlon,1+(nlat-2)*nlon+j);return {vertices,indices};}
export function icoSphere(level=2){
 const t=(1+Math.sqrt(5))/2;let v=[[-1,t,0],[1,t,0],[-1,-t,0],[1,-t,0],[0,-1,t],[0,1,t],[0,-1,-t],[0,1,-t],[t,0,-1],[t,0,1],[-t,0,-1],[-t,0,1]].map(unit);
 let f=[[0,11,5],[0,5,1],[0,1,7],[0,7,10],[0,10,11],[1,5,9],[5,11,4],[11,10,2],[10,7,6],[7,1,8],[3,9,4],[3,4,2],[3,2,6],[3,6,8],[3,8,9],[4,9,5],[2,4,11],[6,2,10],[8,6,7],[9,8,1]];
 for(let l=0;l<level;l++){const cache=new Map(),next=[];const mid=(a,b)=>{const key=Math.min(a,b)+','+Math.max(a,b);if(!cache.has(key)){cache.set(key,v.length);v.push(unit(add(v[a],v[b])));}return cache.get(key);};for(const [a,b,c] of f){const ab=mid(a,b),bc=mid(b,c),ca=mid(c,a);next.push([a,ab,ca],[b,bc,ab],[c,ca,bc],[ab,bc,ca]);}f=next;}
 return {vertices:v.flat(),indices:f.flat()};
}
