// Primary aneurysmal bone cyst. The medial wall thins in the flared
// metaphysis of the right femur. Leave the condyle and knee intact.
function addAbc(K){
  const sh=SP([[-94,1188],[-86.2,1189.7],[-82,1194],[-77.2,1197.3],
    [-75.1,1200],[-73.9,1204],[-73.6,1207.5],[-74.7,1211],[-73.5,1216],[-74.7,1220],
    [-76.1,1226],[-80,1229.2],[-82.5,1233.1],[-87.4,1235.2],[-94,1233.6],
    [-97.2,1229.2],[-102,1227],[-104.6,1221],[-103.5,1215],[-105.6,1210],
    [-104.9,1203.3],[-101.8,1199],[-101,1193.6],[-98.6,1190]],1.4,false,0.22);
  NEW(add('Femur',sh,0.39,abcMass,{path:'abc',K}))
}

// Positive in the septa. Large rounded chambers share undulating walls.
// A few broader junctions open into smaller spaces. The outermost
// locules turn back before reaching residual marrow and trabeculae.
function abcWall(x,y,d){
  const u=0.8*x+0.6*y+3550*(vnoise(x/5400,y/4600,6130)-0.5)+450*(vnoise(x/930,y/1250,6131)-0.5),
    v=0.8*y-0.6*x+3450*(vnoise(x/4500,y/5400,6132)-0.5)+480*(vnoise(x/1350,y/1070,6133)-0.5),
    width=105+400*vnoise(x/2100,y/1540,6134);
  voroB(u,v,6200,0.93,6135,1060);
  let wall=width-vBS;
  if(wall>100){
    voroB(u,v,1570,0.91,6136,295);
    wall=mn(wall,sMax(490-wall,120-vBS+470*(vnoise(x/1120,y/950,6137)-0.35),145))
  }
  return sMax(wall,1000*d+450+width,450)+72*(vnoise(x/167,y/194,6138)-0.5)+
    17*(vnoise(x/39,y/31,6139)-0.5)
}

// Loose clot and packed erythrocytes, with variable washout between
// spaces and within a single chamber. No vascular lining at the edge.
function abcFill(x,y,retention,px){
  // Trace the same wisps of clot at cell centres and in the low-power
  // stain. Change their direction from lake to lake. As the finer bands
  // drop out, soften the transition from scattered cells to dense clot.
  const bulk=0.52*vnoise(x/2800,y/1780,6140)+0.28*vnoise(x/720,y/390,6141)+0.52*(retention-0.5),
    strands=det(px,32,160),spread=0.21+0.066*(1-det(px,12,100));
  let clot=0;
  if(strands){
    const slope=0.12*((floor(256*retention)&15)-7.5),u=x+slope*y,v=y-slope*x,
      bend=v+190*(vnoise(x/347,y/290,6142)-0.5)+28*speck(u/64,v/54);
    clot=0.133*strands*speck(u/137,bend/61)+0.094*det(px,17,62)*speck(bend/23,u/47)+
      0.08*det(px,8,29)*speck(x/17,y/18)
  }
  return 0.045+0.91*sstep(0.4-spread,0.4+spread,bulk+clot)
}
function abcRed(x,y,px,dx,dy,i,j,wall,giant,o,retention){
  const u=x-dx,v=y-dy;
  if(h2(i,j,6159)>abcFill(u,v,retention,px))return 0;
  if(wall> -22&&abcWall(u,v,sdf(o.sh,u/1000,v/1000))> -3.6)return 0;
  if(giant> -15&&abcGiant(u,v,o)> -3.6)return 0;
  return redFree(dx,dy,px,3.52,hi(i,j,6160))
}
function abcBlood(x,y,px,wall,giant,o,retention){
  const fill=abcFill(x,y,retention,px),fine=det(px,2.25,5.4);
  oE=0.08+0.04*fill;
  oR=(0.762+0.08*fill)*fill;
  // The small clumps still break up the stain after individual red
  // cells become too small to resolve. Fade each scale independently.
  if(fine<1&&px<44){
    const grain=det(px,4,12)*speck(0.12*x+0.08*y,0.12*y-0.08*x)+
      0.58*det(px,10,44)*speck(0.05*x-0.03*y,0.05*y+0.03*x);
    oR+=mn(0.25*sqrt(fill),0.62*oR)*grain
  }
  if(fine){
    voro2(x,y,6.52,0.69,6158);
    let r=vF<5.7?abcRed(x,y,px,vDx,vDy,vI,vJ,wall,giant,o,retention):0;
    if(vF2<5.7)r=mx(r,abcRed(x,y,px,wDx,wDy,wI,wJ,wall,giant,o,retention));
    oR=mix(oR,0.17*fill-Math.log(1-0.71*mn(1,r))/0.82,fine);
    oE+=fine*(0.04*fill+0.07*speck(x/3,y/3));oY=0.044*r*fine
  }
  gLab='Aneurysmal bone cyst · blood-filled space'
}

// Curving seams of reactive woven bone within a subset of the septa.
// The cells in their lacunae do not follow parallel lamellae.
function abcBone(x,y,wall){
  const amount=vnoise(x/670,y/810,6143),
    seam=vnoise(x/330,y/260,6144)+0.21*vnoise(x/88,y/78,6145)-0.605;
  return sMin(wall-52,480*(0.24*(amount-0.32)-abs(seam)),44)
}

// Choose each giant cell at its centre. They cluster in patches near
// the edge of the blood, leaving stretches of bland spindle cells.
function abcGiant(x,y,o){
  voro(x,y,69,0.82,6146);
  if(vF>38)return -40;
  const i=vI,j=vJ,dx=vDx,dy=vDy,p=o.giants,k=((i+13*j)&63)*5;
  if(p[k]!==i||p[k+1]!==j){
    p[k]=i;p[k+1]=j;p[k+2]=0;
    const h=hi(i,j,6146),u=(i+0.5+((h&65535)/65536-0.5)*0.82)*69,
      v=(j+0.5+((h>>>16)/65536-0.5)*0.82)*69,
      cluster=sstep(0.36,0.64,vnoise(u/205,v/185,6147)),
      r=mn(15+11*h2(i,j,6148),cellInr(i,j,69,0.82,6146)-3.5);
    if(r>12&&h2(i,j,6149)<cluster*0.92){
      const d=sdf(o.sh,u/1000,v/1000),w=abcWall(u,v,d);
      if(w>0&&w<225&&d< -0.35&&abcBone(u,v,w)< -r*1.5){
        const a=PI*h2(i,j,6150);
        p[k+2]=r;p[k+3]=cos(a);p[k+4]=sin(a)
      }
    }
  }
  if(!p[k+2])return -40;
  const u=dx*p[k+3]+dy*p[k+4],v=dy*p[k+3]-dx*p[k+4];
  return p[k+2]-hyp(u,1.24*v)+5*(vnoise(x/13,y/12,6151)-0.5)+1.5*(vnoise(x/4,y/5,6152)-0.5)
}

// Decide once per nuclear profile whether it belongs to a giant cell,
// a fibroblast, an osteoblast along a spicule, or an embedded osteocyte.
function abcSite(i,j,k,o){
  const p=o.nuclei,h=hi(i,j,6153),
    x=(i+0.5+((h&65535)/65536-0.5)*0.73)*8.6,
    y=(j+0.5+((h>>>16)/65536-0.5)*0.73)*8.6,
    room=cellInr(i,j,8.6,0.73,6153);
  p[k]=i;p[k+1]=j;p[k+2]=0;
  if(room<2.3)return;
  const d=sdf(o.sh,x/1000,y/1000);
  if(d> -1.1&&metaphysisRoom(x,y,o,d)<6)return;
  const wall=abcWall(x,y,d),giant=abcGiant(x,y,o),bone=abcBone(x,y,wall),
    t=h2(i,j,6154),z=h2(i,j,6155);
  let kind=1,c=1,s=0;
  if(giant>4.25)kind=2;
  else if(wall<6||giant> -4||abs(bone)<4)return;
  else if(bone>0){
    if(t>0.24||room<3.4)return;
    kind=4
  }else if(bone> -14)kind=3;
  else if(t>0.36+0.52*vnoise(x/306,y/280,6156))return;
  const a=kind===1?1.2*(z-0.5):PI*z;
  if(kind===1){fibDir(x,y);c=fbC;s=fbS}
  p[k+2]=kind;p[k+3]=c*cos(a)-s*sin(a);p[k+4]=s*cos(a)+c*sin(a);
  p[k+5]=mn(room,kind===1?5.7:3.5+0.6*z);
  p[k+6]=mn(0.83*room,kind===1?1.32+0.91*t:2.42+0.55*t);
  p[k+7]=z
}
function abcCells(x,y,px,o){
  voro(x,y,8.6,0.73,6153);
  const i=vI,j=vJ,dx=vDx,dy=vDy,p=o.nuclei,k=((i+23*j)&255)*8;
  if(p[k]!==i||p[k+1]!==j)abcSite(i,j,k,o);
  const kind=p[k+2];
  if(!kind)return;
  const c=p[k+3],s=p[k+4],r=p[k+5],b=p[k+6],z=p[k+7],
    u=dx*c+dy*s,v=dy*c-dx*s,q=hyp(u/r,v/b);
  if(kind===4){
    const lacuna=aa((1-q)*b,px);
    oE=mix(oE,0.1,lacuna);oH=mix(oH,nucl(u,v,r*0.74,b*0.58,1,0,px,2,0.18),lacuna);
    return
  }
  const n=nucl(u,v,r,b,1,0,px,1.84+0.36*z,kind===1?0.34:0.62);
  if(kind!==2){
    const body=aa((1.64-q)*b,px+0.7);
    oH+=body*(kind===3?0.22:0.07);
    oE=mix(oE,0.31+0.12*z,body);
    if(kind===3&&body>0.5)gLab='Aneurysmal bone cyst · osteoblast'
  }
  oH=mx(oH,n);oE=mix(oE,0.17,nM)
}
function abcMass(x,y,px,d,o){
  const room=metaphysisRoom(x,y,o,d);
  if(room<0)return metaphysisRemnant(x,y,px,d,room);
  const wall=abcWall(x,y,d);
  // abcWall leaves the indices of the chamber in vI and vJ.
  const retention=wall<0?h2(vI,vJ,6157):0,large=det(px,10,45);
  // Allow for the slope of the warped wall when looking for projecting
  // cells. Deep in a lake there is no need to visit the septal cell grid.
  const near=large&&wall> -140;
  if(near&&!o.giants){
    o.giants=new Float64Array(64*5);o.nuclei=new Float64Array(256*8);
    retainFields(o,'giants','nuclei')
  }
  // A cell whose centre lies in the septum may project into the lake.
  // Its cytoplasm and nuclei share one outline on both sides of the wall.
  const giant=near?abcGiant(x,y,o):-40;
  if(wall<0&&giant<=0)return abcBlood(x,y,px,wall,giant,o,retention);
  const detail=det(px,1.25,6),profile=large*aa(giant,px+0.25),
    bone=aa(abcBone(x,y,wall),px+0.4)*(1-profile),
    cells=vnoise(x/306,y/280,6156);
  gLab=giant>0?'Aneurysmal bone cyst · osteoclast-like giant cell':
    bone>0.5?'Aneurysmal bone cyst · reactive woven bone':'Aneurysmal bone cyst · fibrous septum';
  const H=mix(mix(0.114+0.091*cells,0.26,profile),0.147,bone),
    E=mix(mix(0.47-0.13*cells,0.702,profile),1.095,bone);
  if(!detail){oH=H;oE=E;return}
  const grain=speck(x/2,y/2)*det(px,0.55,2.5);
  oH=mix(mix(0.053,0.115,profile),0.118,bone);
  oE=mix(mix(0.52-0.14*cells+0.39*(fibTex(x,y)-0.5),0.79,profile),1.16,bone)+0.13*grain;
  abcCells(x,y,px,o);
  oH=mix(H,oH,detail)-0.05*detail*(1-detail);oE=mix(E,oE,detail)
}
