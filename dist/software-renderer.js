// CPU Canvas fallback for browsers without WebGL. Physics uses the same Float64 worker.
import * as THREE from 'three';
export class SoftwareRenderer{
 constructor(){this.domElement=document.createElement('canvas');this.ctx=this.domElement.getContext('2d');this.pixelRatio=1;this.isSoftwareRenderer=true;}
 setPixelRatio(r){this.pixelRatio=Math.min(r,1.5);}
 setSize(w,h){this.width=w;this.height=h;this.domElement.width=Math.round(w*this.pixelRatio);this.domElement.height=Math.round(h*this.pixelRatio);}
 render(scene,camera){
  const ctx=this.ctx,w=this.width,h=this.height;if(!w||!h)return;ctx.setTransform(this.pixelRatio,0,0,this.pixelRatio,0,0);ctx.fillStyle='#0d1727';ctx.fillRect(0,0,w,h);scene.updateMatrixWorld();camera.updateMatrixWorld();camera.matrixWorldInverse.copy(camera.matrixWorld).invert();
  const vp=new THREE.Matrix4().multiplyMatrices(camera.projectionMatrix,camera.matrixWorldInverse),stack=[],sun=new THREE.Vector3(-.4,-.5,1).normalize(),world=new THREE.Vector3(),normal=new THREE.Vector3();
  scene.traverseVisible(o=>{
   if(!(o.isMesh||o.isLine||o.isPoints)||!o.geometry||!o.material.visible)return;const g=o.geometry,mat=Array.isArray(o.material)?o.material[0]:o.material,pos=g.attributes.position,attr=g.attributes.color,idx=g.index,pts=[];
   for(let i=0;i<pos.count;i++){world.fromBufferAttribute(pos,i).applyMatrix4(o.matrixWorld).applyMatrix4(vp);pts.push([(world.x*.5+.5)*w,(-world.y*.5+.5)*h,world.z]);}
   const order=k=>idx?idx.array[k]:k,count=idx?idx.count:pos.count;
   if(o.isMesh){
    const nm=new THREE.Matrix3().getNormalMatrix(o.matrixWorld);
    for(let j=0;j<count;j+=3){const a=order(j),b=order(j+1),c=order(j+2),p=[pts[a],pts[b],pts[c]];if(p.some(v=>v[2]<-1||v[2]>1))continue;let col=mat.color.clone();if(mat.vertexColors&&attr)col.setRGB(attr.getX(a),attr.getY(a),attr.getZ(a));normal.fromBufferAttribute(g.attributes.normal,a).applyMatrix3(nm).normalize();const light=.56+.44*Math.max(0,normal.dot(sun));col.multiplyScalar(light);stack.push({kind:0,p,z:(p[0][2]+p[1][2]+p[2][2])/3,color:col.getStyle(),alpha:mat.opacity});}
   }else if(o.isPoints){for(let j=0;j<pts.length;j++){const p=pts[j];if(p[2]<-1||p[2]>1)continue;stack.push({kind:2,p,z:p[2]-.00001,color:mat.color.getStyle(),alpha:mat.opacity});}}
   else {const step=o.isLineSegments?2:1;for(let j=0;j<count-1;j+=step){const a=order(j),b=order(j+1),p=[pts[a],pts[b]];if(p.some(v=>v[2]<-1||v[2]>1))continue;let col=mat.color.clone();if(mat.vertexColors&&attr)col.setRGB(attr.getX(a),attr.getY(a),attr.getZ(a));stack.push({kind:1,p,z:o.userData.background?2:(p[0][2]+p[1][2])/2-.000002,color:col.getStyle(),alpha:mat.opacity});}}
  });
  stack.sort((a,b)=>b.z-a.z);
  for(const s of stack){ctx.globalAlpha=s.alpha;ctx.fillStyle=ctx.strokeStyle=s.color;if(s.kind===2){ctx.beginPath();ctx.arc(s.p[0],s.p[1],1.7,0,Math.PI*2);ctx.fill();}else {ctx.beginPath();ctx.moveTo(s.p[0][0],s.p[0][1]);ctx.lineTo(s.p[1][0],s.p[1][1]);if(s.kind===0){ctx.lineTo(s.p[2][0],s.p[2][1]);ctx.closePath();ctx.fill();ctx.lineWidth=.4;ctx.stroke();}else{ctx.lineWidth=.9;ctx.stroke();}}}
  ctx.globalAlpha=1;
 }
}
