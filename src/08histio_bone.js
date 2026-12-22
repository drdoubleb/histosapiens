// Langerhans cell histiocytosis of the left parietal bone, and the
// symmetrical sclerosis of Erdheim–Chester disease about both knees.
// Marrow gives way at the scale of whole fat cells and of the precursors
// in the cords between them. Return the room beside a kept fat cell, or -1
// where the native marrow stays.
function hxMarrow(x,y,z,o,front){
  if(z>=165)return z;
  voroB(x,y,78,0.9,36);
  const u=x-vDx,v=y-vDy,b=vB,keep=front(u,v)>0;
  if(!(b<6?marrowCordSide(x,y,o,keep,front,true):keep))return -1;
  return mx(0,mx(b-2,z-95))
}

// ----- skull -----
// The hole is an ellipse with its centre beside the outer table, so the
// outer table is lost more widely than the inner. Periosteum and dura
// still cover it. The wall and its osteoclasts are those of 08mm_bone.js.
const LSK=1.27,LSO=7.24;
function addHistioSkull(){
  const def=mmDefects[5],sh=EL(def[0]/1000,7.45,9,4.4,0.06,1);
  hxSite(add('Skull',sh,0,lchSkull,{path:'lch',red:0.8,def,room:lchSkullRoom,
    rim:{n:5,shp:null,ct:0,tag:LCHN+'osteoclast'},front:(x,y)=>mmBoneLevel(x,y,def)}))
}
function lchDiploe(x,y,D){return D>2.8&&D<5.8&&trabN(x,y)>=0.07}
function lchSkullRoom(x,y,o){
  const D=sdf(S.cav,x/1000,y/1000),z=mmBoneLevel(x,y,o.def);
  if(z<0||D<LSK||D>LSO)return -1;
  let room=mn(D-LSK,LSO-D)*1000-52;
  if(z<165)room=mn(room,lchDiploe(x,y,D)?hxMarrow(x,y,z,o,o.front):mmCutRoom(x,y,o.rim,0,z));
  return room
}
function lchSkull(x,y,px,d,o){
  const D=sdf(S.cav,x/1000,y/1000);
  if(D<1.2||D>=7.4)return false;
  const z=mmBoneLevel(x,y,o.def);
  if(z< -150)return false;
  let room=z;
  if(z<165){
    if(lchDiploe(x,y,D)){
      room=px>14?z:hxMarrow(x,y,z,o,o.front);
      if(room<0)return false
    }else{
      room=mmCutRoom(x,y,o.rim,px,z);
      if(room===-1e9)return;
      if(room<=0)return false
    }
  }
  const edge=mn(D-LSK,LSO-D)*1000;
  if(edge<34){
    // Thickened fibrous periosteum on the scalp side and a thin fibrous
    // layer against the dura.
    gLab=D>4?'Periosteum':'Dense connective tissue';
    if(D<4)gOrg='Dura mater';
    fibro(x,y,px,0.76,29);return
  }
  gLab=LCHN+'stroma';
  lchCells(x,y,px,mn(room,edge-34),o,0.40,8030)
}

// ----- knees -----
// Bilateral, symmetrical and centred on the metadiaphysis. The epiphyses
// beyond the growth plate scar are spared. Thickened trabeculae with
// cement lines crowd a marrow of foamy histiocytes and collagen.
function addEcdBone(K){
  const s=K.s,q=(x0,y0,x1,y1)=>mkShape(s>0?[x0,y0,x1,y0,x1,y1,x0,y1]:[-x1,y0,-x0,y0,-x0,y1,-x1,y1],1.4,0.25),
    tr=(Y,y0,y1)=>{const u=(Y-y0)/(y1-y0);return sstep(0.1,0.3,u)*sstep(0.9,0.7,u)};
  function bone(name,sh,red,dep,ct,y0,y1,load){
    const o=hxSite(add(name,sh,0,ecdBone,{path:'ecd',red,room:ecdBoneRoom,load,dep,foam:0.62,
      ct:Y=>mix(1,ct,tr(Y,y0,y1)),tr:Y=>1-0.92*tr(Y,y0,y1)}));
    o.front=(x,y)=>ecdLevel(x,y,o)
  }
  // The ends follow the bowed line of the old growth plate.
  bone('Femur',q(64,1114,137,1236),0.3,K.dF,5,875,1265,(X,Y)=>{const u=(s*X-99)/27,y=Y+3.6*u*u;return sstep(1117,1143,Y)*sstep(1234,1223,y)});
  bone('Tibia',q(63,1286,130,1394),0.1,K.dT,4.5,1269,1639,(X,Y)=>{const u=(s*X-98)/27,y=Y-2.6*u*u;return sstep(1288,1300,y)*sstep(1392,1364,Y)})
}
function ecdLevel(x,y,o){ // µm within the infiltrate, with islands of preserved marrow
  const L=o.load((x+2600*(vnoise(x/7100,y/6900,8049)-0.5))/1000,(y+7400*(vnoise(x/8600,y/11900,8050)-0.5))/1000);
  if(L<=0)return -500;
  // The finer noise is left out where it cannot bring the edge near.
  const z=1450*(L*0.56-0.47+0.62*(vnoise(x/2650,y/3420,8040)-0.13));
  return z<-400||z>500?z:z+246*(vnoise(x/640,y/690,8041)-0.5)+90*(vnoise(x/170,y/181,8042)-0.5)
}
// Half the thickness of a trabecula in the units of trabN. New bone is laid
// down most heavily against the cortex.
function ecdPlate(x,y,o,z,depth,n){
  if(n>0.49)return 0.33; // clear of the thickest plate
  const Y=y/1000,k=sstep(20,900,z)*o.load(x/1000,Y);
  return 0.07*o.tr(Y)+k*(0.047+0.085*vnoise(x/1180,y/1640,8043)+0.022*(vnoise(x/205,y/231,8044)-0.5)+0.12*sstep(1500,0,depth))
}
function ecdBoneRoom(x,y,o){
  const X=x/1000,Y=y/1000,depth=(o.dep(X,Y)-o.ct(Y))*1000;
  if(depth<4)return -1;
  const z=ecdLevel(x,y,o);
  if(z<=0)return -1;
  const n=trabN(x,y),a=ecdPlate(x,y,o,z,depth,n);
  if(n<=a)return -1;
  let room=hxMarrow(x,y,z,o,o.front);
  if(room<0)return -1;
  return mn(mn(room,depth-4),n-a>0.12?1e3:trabD(x,y,a,n)-5.5)
}
function ecdBone(x,y,px,d,o){
  const X=x/1000,Y=y/1000,dep=o.dep(X,Y);
  if(dep<1.3)return false;
  const depth=(dep-o.ct(Y))*1000;
  if(depth<=0)return false;
  const z=ecdLevel(x,y,o);
  if(z<= -120)return false;
  const n=trabN(x,y),native=0.07*o.tr(Y);
  if(z<=0&&(n<native||px>14))return false;
  const a=ecdPlate(x,y,o,mx(z,0),depth,n);
  if(n<native&&z>0&&z<20)return false;
  let room=z;
  if(n>=a){
    room=px>14?z:hxFar(hxMarrow(x,y,z,o,o.front),z,px);
    if(room<0)return false
  }
  // Far off, the share of bone in a pixel eases across its edge.
  if(px>18){
    const q=1000*(n-a),band=0.5*px,b=sstep(band,-band,q),w=detL(px,18,96);
    ecdBoneFar(x,y,px,b);
    if(!w)return;
    const h=oH,e=oE,l=gLab;oH=0;oE=0;
    ecdBoneDetail(x,y,px,o,n,a,room,depth);
    oH=mix(h,oH,w);oE=mix(e,oE,w);if(w<0.5)gLab=l;return
  }
  ecdBoneDetail(x,y,px,o,n,a,room,depth)
}
function ecdBoneFar(x,y,px,b){
  const t=ecdFoam(x,y,{foam:0.62});
  oH=mix(0.05+0.055*t,0.125,b);oE=mix(0.62-0.33*t,1.03,b);
  oMarker=hxStain()===4?0.33*t*(1-b):0;
  gLab=ECDN+(b>0.5?'thickened trabecula':'fibrosis and foamy histiocytes')
}
function ecdBoneDetail(x,y,px,o,n,a,room,depth){
  ocNear=0;
  if(n<a){
    gLab=ECDN+'thickened trabecula';
    trabMatrix(x,y,px,n,a);
    // Scalloped cement lines record successive episodes of remodelling.
    const w=det(px,2,9);
    if(w){
      const t=(n/a)*3.4+1.15*vnoise(x/61,y/66,8045)+0.36*vnoise(x/19,y/21,8046),f=t-floor(t),
        g=mn(f,1-f)*a*1000/3.4;
      oH+=0.42*w*line(g,1.0,px)*sstep(0.98,0.9,n/a)
    }
    return
  }
  if(n-a<0.03&&px<14){
    const b=trabD(x,y,a,n),w=2.7+5.6*sstep(0.5,0.76,vnoise(x/176,y/163,8047));
    if(b<w){trabLine(x,y,px,b,w);return}
    room=mn(room,b-5.5)
  }
  gLab=ECDN+'fibrosis';
  ecdCells(x,y,px,mn(room,depth-4),o,0.66,8048)
}
