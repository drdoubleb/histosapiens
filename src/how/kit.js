// ===== what a recipe draws with =====
// The build puts the slide's own code in front of this: hashing, noise, scattered cells, nuclei and red cells (src/01_core.js),
// the texture of a section and of chromatin (src/08_section.js) and collagen (src/03_tissues_basic.js). So a recipe here is
// not an imitation of the slide. With the same numbers it puts the same nucleus in the same place.
// Everything in this file runs in the workers as well as in the page.
const {min,max,log,pow}=Math,SLOT=24,MOST=24;
// One slot for each set of cells a recipe finds at the current pixel (language.js, PARTS). For cells: 0 dx, 1 dy, 2 distance to
// the seed, 3 i, 4 j, 5 distance to the border, 6 and 7 the direction of that border, 8 x and 9 y of the seed, 10 distance to the
// second border, 11 to 15 dx, dy, distance, i and j of the second nearest seed, 16 x and 17 y as given, 18 size, 19 jitter, 20 seed.
// For a row: 0 place across the cell, 1 its width, 3 which cell, 4 which row, 5 how many close the ring. 21 tells a row from cells.
const S=new Float64Array(SLOT*MOST);
let fieldX=0,fieldY=0;   // the place on the slide that x = 0, y = 0 stands for, in µm

function point(x,y){gX=x+fieldX;gY=y+fieldY}
function sq(v){return v*v}
function fold(v,period){return abs(v-period*floor(v/period+0.5))}
function wave(v,period,px){period=abs(period);return px*2.5<period?sin(v*TAU/period)*det(px,period*0.15,period*0.4):0}
function landscape(x,y,size,seed,ax,ay){return vnoise(x/size+ax,y/size+ay,seed)}
// want: 1 the borders as well, 2 the second nearest seed as well
function cells(x,y,size,jit,seed,ax,ay,o,want){
  size=size>0.5?size:0.5;jit=c01(jit);seed=floor(seed);
  let X=(x/size+ax)*size,Y=(y/size+ay)*size;
  if(want&1){
    // Follicles and nests have gently uneven outlines, as in roundUnit of the slide.
    const d=mn(2.5,size*0.078)*secDetail,u=X*0.082,v=Y*0.082;
    X+=d*speck(u,v);Y+=d*speck(u+57,v+11);
    unitBorder(X,Y,size,jit,seed);
    S[o+5]=vB;S[o+6]=vNx;S[o+7]=vNy;
    let next=1e9;
    for(let p=(seed&15)*80+6,end=p+72,best=vB+1e-9;p<end;p+=3){
      const q=sides[p+2]-sides[p]*vDx-sides[p+1]*vDy;
      if(q>best&&q<next)next=q
    }
    S[o+10]=next
  }
  if(want&2){
    voro2(X,Y,size,jit,seed);
    S[o+11]=wDx;S[o+12]=wDy;S[o+13]=vF2;S[o+14]=wI;S[o+15]=wJ
  }else if(!want)voro(X,Y,size,jit,seed);
  S[o]=vDx;S[o+1]=vDy;S[o+2]=vF;S[o+3]=vI;S[o+4]=vJ;S[o+8]=x-vDx;S[o+9]=y-vDy;
  S[o+16]=x;S[o+17]=y;S[o+18]=size;S[o+19]=jit;S[o+20]=seed;S[o+21]=0
}
function inner(o){return cellInr(S[o+3],S[o+4],S[o+18],S[o+19],S[o+20])}
function rounded(o,soft){
  const t=soft-(S[o+10]-S[o+5]);
  return t>0?S[o+5]-0.25*t*t/soft:S[o+5]
}
function around(f,n,o){
  n=mx(1,floor(n+0.5));
  const t=(atan2(S[f+1],S[f])/TAU+0.5)*n,k=floor(t);
  S[o]=t-k-0.5;S[o+1]=TAU*S[f+2]/n;S[o+3]=k%n;S[o+4]=S[f+3]*31+S[f+4];S[o+5]=n;S[o+21]=1
}
function along(s,width,id,o){
  width=width>0.1?width:0.1;
  const t=s/width,k=floor(t);
  S[o]=t-k-0.5;S[o+1]=width;S[o+3]=k;S[o+4]=floor(id);S[o+5]=0;S[o+21]=1
}
// Turns to the next nearest cell, and back when called again.
function neighbor(o){
  if(S[o+21]){
    const back=S[o+22],to=back?-back:S[o]<0?-1:1,n=S[o+5];
    S[o]-=to;S[o+22]=back?0:to;
    const k=S[o+3]+to;
    S[o+3]=n?(k+n)%n:k;
    return
  }
  for(let k=0;k<5;k++){const v=S[o+k];S[o+k]=S[o+11+k];S[o+11+k]=v}
  S[o+8]=S[o+16]-S[o];S[o+9]=S[o+17]-S[o+1]
}
function nucleus(u,v,a,b,dens,ves,turn,px){
  if(!(a>0.05&&b>0.05&&dens>0))return 0;
  return turn?nucl(u,v,a,b,cos(turn),sin(turn),px,dens,c01(ves)):nucl(u,v,a,b,1,0,px,dens,c01(ves))
}
// The capillaries of the thyroid: cells follow one another along the border, whole, whichever side of it this pixel is on.
function capillary(o,width,share,px){
  const b=S[o+5];
  if(b>width+px)return 0;
  const t=abs((S[o+16]+fieldX)*S[o+7]-(S[o+17]+fieldY)*S[o+6])/9,k=floor(t),h=hi(k,0,113);
  if((h&255)>=share*256)return 0;
  return redCut(9*(t-k-0.5)+(h2(k,0,114)-0.5)*1.65,b,px,mn(2.9,width),h,0.84)*sstep(4,9,S[o+10]-b)
}
function redCells(x,y,share,px){return rbcM(x+fieldX,y+fieldY,px,5,share)}
function fibers(x,y){return fibTex(x+fieldX,y+fieldY)}
function fiberTurn(x,y){fibDir(x+fieldX,y+fieldY);return atan2(fbS,fbC)}
function uneven(x,y){oH=1;oE=oR=0;sectionStain(x+fieldX,y+fieldY);return (oH-1)/1.23}

// A compiled recipe (language.js) becomes a function here. The source it is given was written by the compiler from its
// own list of functions. Text from the page never reaches this line.
const LENT={PI,TAU,S,min,max,log,pow,abs,sqrt,floor,sin,cos,atan2,exp,sq,wave,fold,landscape,point,cells,inner,rounded,around,along,neighbor,
  nucleus,capillary,redCells,fibers,fiberTurn,uneven,h2,aa,line,bandC,sstep,mix,c01,hyp,speck};
function build(source){
  return new Function(Object.keys(LENT).join(','),'"use strict";return function(P,x0,y0,px,w,h,D,F,V){'+source+'}')(...Object.values(LENT))
}

// Fills a tile. unit is the size of a pixel of the screen in µm, which stays the same in a coarse preview: the outlines and
// contours of a map are drawn to that width.
let fieldF=null;
function draw(run,P,field,show,x0,y0,px,w,h,unit){
  const out=new Uint8ClampedArray(w*h*4);
  fieldX=field.x;fieldY=field.y;sectionLevel(px);
  if(!show)run(P,x0,y0,px,w,h,out,null,null);
  else if(show.cells){
    const n=w*h*3;if(!fieldF||fieldF.length<n)fieldF=new Float32Array(n);
    run(P,x0,y0,px,w,h,null,fieldF,null);tintCells(fieldF,out,px,unit)
  }else{   // one pixel more on each side, for the slope
    const n=(w+2)*(h+2);if(!fieldF||fieldF.length<n)fieldF=new Float32Array(n);
    run(P,x0-px,y0-px,px,w+2,h+2,null,fieldF,null);tintMap(fieldF,out,px,unit,w,h,show)
  }
  for(let q=3;q<out.length;q+=4)out[q]=255;
  return out
}
// A program made once and kept with it
function runner(p){return p.run||=build(p.source)}
// The numbers every line gives at one point.
function read(run,P,field,x,y,px,n){
  const V=new Float64Array(n);
  fieldX=field.x;fieldY=field.y;sectionLevel(px);
  run(P,x-px/2,y-px/2,px,1,1,null,null,V);
  return V
}

// ----- maps of the steps that come before any stain -----
// Violet for the inside of things and pink for what lies between them, as with the two dyes.
const TINTS=[[214,205,247],[247,208,223],[190,178,240],[250,226,213],[229,196,238],[240,187,208],[203,214,250],[236,222,250]];
function tintCells(F,out,px,unit){
  for(let o=0,q=0;q<out.length;o+=3,q+=4){
    const t=F[o]*8,c=TINTS[t&7],shade=1-0.1*(t-floor(t)),edge=line(F[o+1],0.75*unit,px),dot=aa(3.4*unit-F[o+2],px),ring=aa(5*unit-F[o+2],px);
    for(let k=0;k<3;k++){
      let v=c[k]*shade;
      v+=(255-v)*mx(edge,ring);
      out[q+k]=v+([72,50,110][k]-v)*dot
    }
  }
}
const UP=[[250,246,253],[216,207,248],[157,144,230],[92,74,170],[52,38,104]],DOWN=[[250,246,253],[250,220,231],[246,190,209],[238,160,188]];
// (Where an edited equation has no value, i is 0 and the color comes out black, as it does in a stained picture.)
function ramp(list,t,k){t=c01(t)*(list.length-1);const i=mn(list.length-2,floor(t))|0;return mix(list[i][k],list[i+1][k],t-i)}
// show: {low, high} the values at the two ends of the colors, {every} between contours, {zero} to mark where the value is 0
function tintMap(F,out,px,unit,w,h,show){
  const W=w+2,{low=0,high,every,zero}=show;
  for(let j=0,q=0;j<h;j++)for(let i=0;i<w;i++,q+=4){
    const o=(j+1)*W+i+1,v=F[o],slope=mx(1e-9,hyp(F[o+1]-F[o-1],F[o+W]-F[o-W])/(2*px)),edge=1/slope;   // slope: per µm
    const list=v<0&&low<0?DOWN:UP,t=v<0&&low<0?v/low:(v-mx(0,low))/(high-mx(0,low));
    let c=0;
    if(every&&v>low-every&&v<high+every)c=0.42*line(abs(v-every*floor(v/every+0.5))*edge,0.45*unit,px)*sstep(3,7,every*edge/unit);
    const z=zero?line(abs(v)*edge,1.1*unit,px):0;
    for(let k=0;k<3;k++){
      let a=ramp(list,t,k);
      a+=([60,40,96][k]-a)*c;
      out[q+k]=a+([38,24,62][k]-a)*z
    }
  }
}
const tint=v=>TINTS[v*8&7].map(c=>floor(c*(1-0.1*(v*8-floor(v*8)))-36));
return {SLOT,MOST,build,runner,draw,read,tint};
