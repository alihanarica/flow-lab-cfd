import fs from 'node:fs';
import {Worker} from 'node:worker_threads';
import assert from 'node:assert/strict';
const runner=`import {parentPort} from 'node:worker_threads'; globalThis.self={};globalThis.postMessage=d=>parentPort.postMessage(d);await import(${JSON.stringify(new URL('../dist/solver-worker.js',import.meta.url).href)});parentPort.on('message',data=>self.onmessage({data}));`;
async function execute(payload){return new Promise((resolve,reject)=>{const w=new Worker(new URL('data:text/javascript,'+encodeURIComponent(runner)));w.on('error',reject);w.on('message',d=>{if(d.type==='error'){w.terminate();reject(Error(d.message));}if(d.type==='result'||d.type==='validation'){w.terminate();resolve(d);}});w.postMessage(payload);});}
const reports=[];
for(const kind of ['tb3','akinci','kizilelma']){
 const mesh=JSON.parse(fs.readFileSync(new URL(`../dist/models/${kind}-800.json`,import.meta.url)));
 const r=await execute({type:'solve',mesh,params:{alpha:4,beta:0,lines:36,speed:50}});
 assert(r.converged);assert(r.cp.every(Number.isFinite));assert(r.paths.length>20);assert(r.paths.every(p=>p.points.every(Number.isFinite)));
 reports.push({kind,panels:r.panels,seconds:r.seconds,residual:r.residual,holdoutRms:r.holdoutRms,holdoutMax:r.holdoutMax,netSource:r.netSource,paths:r.paths.length,stopped:r.stopped});console.log(reports.at(-1));
}
const v=await execute({type:'validate'});assert(v.passed);console.log('sphere validation',v.levels);
fs.writeFileSync(new URL('../verification.json',import.meta.url),JSON.stringify({examples:reports,validation:v},null,2));
