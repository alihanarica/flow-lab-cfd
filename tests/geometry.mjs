import fs from 'node:fs';
import assert from 'node:assert/strict';
import {prepareMesh,panels,checkIntersections} from '../dist/math.js';
for(const file of fs.readdirSync(new URL('../dist/models/',import.meta.url))){
 const model=JSON.parse(fs.readFileSync(new URL('../dist/models/'+file,import.meta.url))),mesh=prepareMesh(model);
 assert.equal(mesh.components,1);checkIntersections(mesh,panels(mesh));assert(mesh.volume>0);
 console.log('PASS',file,mesh.indices.length/3,'closed, oriented, connected surface');
}
