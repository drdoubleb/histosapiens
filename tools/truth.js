// Three panels of one view: the reference build | the working build | the working build rendered eight times finer and averaged down.
// The third panel is what an optical reduction of the fine detail would look like, so it is what the first two should match.
//   node tools/truth.js out.png plane sex cx_mm cy_mm width_um [N=256]
// Prints the root-mean-square colour difference of each of the first two panels from the third. Without a reference build the first
// panel repeats the second.
const {engine,BUILD,REF,hasRef,raster,writePng}=require('./lib.js');const a=process.argv.slice(2);
if(a.length<6){console.log('usage: node tools/truth.js out.png plane sex cx cy width_um [N]');process.exit(1)}
const [out,pl,sx,cx,cy,w]=[a[0],+a[1],+a[2],+a[3],+a[4],+a[5]],n=+a[6]||256;
const B=engine(BUILD,pl,sx),A=hasRef()?engine(REF,pl,sx):B,ia=raster(A,cx,cy,w,n),ib=raster(B,cx,cy,w,n),hi=raster(B,cx,cy,w,n*8),t=new Float32Array(n*n*4);
for(let j=0;j<n*8;j++)for(let i=0;i<n*8;i++){const d=((j>>3)*n+(i>>3))*4,s=(j*n*8+i)*4;t[d]+=hi[s]/64;t[d+1]+=hi[s+1]/64;t[d+2]+=hi[s+2]/64}
const W=n*3+16,img=new Uint8ClampedArray(W*n*4).fill(255);
[ia,ib,t].forEach((im,k)=>{for(let j=0;j<n;j++)for(let i=0;i<n;i++){const d=(j*W+i+k*(n+8))*4,s=(j*n+i)*4;img[d]=im[s];img[d+1]=im[s+1];img[d+2]=im[s+2]}});
writePng(out,W,n,img);
const rms=im=>{let e=0;for(let i=0;i<n*n;i++)for(let c=0;c<3;c++)e+=(im[i*4+c]-t[i*4+c])**2;return Math.sqrt(e/(n*n*3)).toFixed(1)};
console.log(out,'px',(w/n).toPrecision(3),'| difference from the averaged fine view: reference',rms(ia),'working',rms(ib));
