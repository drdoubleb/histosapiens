// The short codes in shared links and the QR codes that hold them. Run with node tools/tests/codes.js.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{ROOT}=require('../lib');
const {codeLetters,shortCode,seeded,qrCode}=new Function(fs.readFileSync(path.join(ROOT,'src/viewer/codes.js'),'utf8')+
  ';return {codeLetters,shortCode,seeded,qrCode}')();

// Links in use depend on these. If one changes, the links of every class that has them stop working.
assert.deepEqual(['ptc','structure-paneth-cell-digestive','find-gbm-a-mitotic-figure'].map(shortCode),['KQAYU','Z7GZJ','LFT9J']);
for(let i=0;i<500;i++)assert.match(shortCode('question '+i),/^[2-9A-HJ-NP-Z]{5}$/);
// The fields and choices of a shared round follow from these on every device.
const rnd=seeded('ptc');assert.deepEqual([rnd(),rnd(),rnd()].map(x=>x.toFixed(6)),['0.329183','0.118353','0.082658']);
let sum=0;const many=seeded('many');for(let i=0;i<20000;i++){const x=many();assert.ok(x>=0&&x<1);sum+=x}
assert.ok(Math.abs(sum/20000-.5)<.01);

// One code for each of the 40 sizes, half of them ending in capitals as links do. When these
// marks were taken, two unrelated programs, jsQR and ZXing, had read the codes. (jsQR has a
// wrong number in its own table for size 23. ZXing read that one.) A new mark needs a new reading.
const sizes=[[17,'P7P4X'],[36,'7JUA5'],[51,'Y8Y3U'],[94,'JLWZN'],[105,'88368'],[161,'P28JK'],[154,'VKKYL'],[233,'QLEKN'],
  [228,'R2K2R'],[331,'GMYM6'],[320,'E3PVG'],[447,'HDBMD'],[425,'3BFBA'],[560,'K77G6'],[518,'3MZ9P'],[719,'G5WVQ'],
  [643,'WPF4B'],[879,'TUHR3'],[792,'WWWYB'],[1053,'UQMZS'],[927,'BWT5S'],[1232,'XZ577'],[1090,'G239H'],[1437,'8TXRA'],
  [1273,'P5AZP'],[1679,'G5YLH'],[1463,'SD4DZ'],[1878,'VWCR8'],[1627,'UUFC6'],[2127,'C39GV'],[1840,'CHHYB'],[2399,'DD9DJ'],
  [2066,'JXZYL'],[2691,'KMEXA'],[2302,'WC4E5'],[2988,'M63DE'],[2563,'VJADS'],[3318,'3CEEC'],[2807,'BMBP4'],[3632,'85Y52']];
function sample(length,i){
  const draw=seeded('text '+i),small='abcdefghijklmnopqrstuvwxyz0123456789=&#/';let text='';
  for(let k=0;k<length;k++)text+=i%2&&k>length*.4?codeLetters[Math.floor(draw()*32)]:small[Math.floor(draw()*40)];
  return text
}
sizes.forEach(([length,mark],i)=>{
  const rows=qrCode(sample(length,i));
  assert.equal(rows.length,i*4+21);assert.ok(rows.every(r=>r.length===rows.length&&r.every(x=>x===0||x===1)));
  assert.equal(shortCode(rows.map(r=>r.join('')).join()),mark,'the code of '+rows.length+' squares has changed')
});
// A round of 50 stays small enough to scan across a room, and a text beyond all sizes gives none.
const link=n=>'https://www.drdoubleb.com/histosapiens/#quiz=resident&set='+Array.from({length:n},(_,i)=>shortCode('question '+i)).join('');
assert.deepEqual([10,20,30,40,50].map(n=>qrCode(link(n)).length),[37,41,49,53,57]);
assert.equal(qrCode('x'.repeat(3000)),null);
console.log('Short codes and '+sizes.length+' sizes of QR code passed.');
