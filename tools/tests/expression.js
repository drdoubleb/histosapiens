// Run with node tools/tests/expression.js.
const assert=require('node:assert/strict');
const compile=require('../../src/playground/expression.js');

const radius=compile('size * (1 + jitter * (u - .5))',['size','u','jitter']);
assert.equal(radius(80,0.75,0.5),90);
assert.equal(radius(60,0.25,0.4),54);
for(const [formula,result] of [
  ['2 + 3 * 4',14],['(2 + 3) * 4',20],['8/2/2-1-1',0],
  ['-2^2',-4],['(-2)^2',4],['2^-2',0.25],['2^3^2',512],
  ['+4 - -1.e-1 + .5E+1',9.1],['sqrt(abs(-16))',4],
  ['min(4, max(2, 8))',4],['sin(0) + cos(0)',1]
])assert.equal(compile(formula)(),result,formula);

for(const formula of ['',' ','1 +','5 6','1..2','1e','(1','1)','2(3)','min(2)',
  'abs(1,2)','max(2,3,4)','sin()','unknown','Infinity','NaN','0x10','2**3',
  'Math.sin(1)','this','__proto__','constructor(1)','toString(1)','x=1',
  'x[0]','x.y','1;alert(2)','1/*2*/+3']){
  assert.throws(()=>compile(formula,['x']),Error,formula)
}
assert.throws(()=>compile(' '.repeat(160)+'1'),/160/);
assert.throws(()=>compile('-'.repeat(64)+'1'),/64/);
assert.throws(()=>compile('1e400'),/finite/);
for(const formula of ['1/0','max(1, -1/0)','sqrt(-1)','10^500','(-2)^.5']){
  assert.throws(()=>compile(formula)(),/finite/,formula)
}
const inverse=compile('1/x',['x']);
for(const n of [undefined,NaN,Infinity,'6',0])assert.throws(()=>inverse(n),/finite/);
assert.equal(inverse(2),0.5);
console.log('Playground formulas passed for precedence, functions, syntax and numeric limits.');
