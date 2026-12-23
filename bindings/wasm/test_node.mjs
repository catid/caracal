import {readFile} from 'node:fs/promises';
import assert from 'node:assert/strict';
import {createCaracal,Profile} from './caracal.mjs';
const api=await createCaracal(await readFile(process.argv[2]??new URL('../../build/wasm/caracal.wasm',import.meta.url)));
assert.equal(api.backend,5);
for(const profile of Object.values(Profile)){
  const n=profile===2?240:275;
  const data=api.render(profile,195,n);
  const camera={fx:600,fy:600,cx:(n-1)/2,cy:(n-1)/2};
  for(const backend of [0,1]){
    const result=api.detect(data,n,n,{profile,camera,backend,side_m:0.3});
    assert.equal(result.length,1);
    assert.equal(result[0].id,195);
    assert.ok(result[0].pose_valid&&Math.abs(result[0].translation[2]-180/(n*.8))<.03);
  }
  assert.throws(()=>api.detect(data.subarray(1),n,n));
}
console.log('PASS 5 profiles, scalar and SIMD128');
