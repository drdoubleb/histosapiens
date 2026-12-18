// Follow the perirenal septum towards the mesentery in the coronal section. Run after build.js.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib'),{ev}=require('./debug');
const E=engine(),sept=(x,y,px)=>E.identify(x,y,px).part==='Fibrous septum';
let last,step;
for(let x=-64100;x<=-63200;x+=20){
  const line=[],low=last===undefined?692750:Math.round(last)-45,high=last===undefined?693220:low+90;
  for(let y=low;y<=high;y++)if(sept(x,y,1))line.push(y);
  assert(line.length>=20&&line.length<=42,'Septum missing or too broad at '+x);
  const lo=line[0],hi=line.at(-1),mid=(lo+hi)/2;
  assert.equal(hi-lo+1,line.length,'Septum doubles back at '+x);
  if(step!==undefined)assert(Math.abs(mid-last-step)<3,'Sharp turn at '+x);
  if(last!==undefined)step=mid-last;
  last=mid;
  // The same tissue on either side of both edges through the transitions in rendering.
  for(const px of [0.5,3.76,15,16,29,30,48]){
    assert(sept(x,lo+2,px)&&sept(x,hi-2,px));
    assert(!sept(x,lo-2,px)&&!sept(x,hi+2,px))}
}

// Each cell rendered beside a septum has its centre on its own side, outside the collagen.
// Where the ordinary tessellation takes over, the two ways of finding the cell already agree.
const rand=rng(21),check=ev(`(x,y)=>{
  const own=fatLobule(x,y),b=vBS;
  if(b<=13.5||b>=165)return 0;
  fatBank(x,y,own,b-13.5);
  if(!flN||fatLobule(fcX,fcY)!==own||vBS<=13.5)return -1;
  if(b<145)return 1;
  const i=fcI,j=fcJ,d=fcD;
  fatSeed(x,y);
  return fcI===i&&fcJ===j&&abs(mn(d,8)-mn(fcD,8))<0.01?2:-2;
}`);
let beside=0,overlap=0;
for(let i=0;i<30000;i++){
  const x=rand()*160000-80000,y=rand()*500000+500000,kind=check(x,y);
  assert(kind>=0,'Cell mismatch at '+x+', '+y);
  if(kind===1)beside++;
  if(kind===2)overlap++}
assert(beside>4500&&overlap>600);
console.log('Adipose septa continuous at seven scales, '+beside+' cell samples beside septa and '+overlap+' at the handoff.');
