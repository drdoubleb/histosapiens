// Psoriatic arthritis in one distal interphalangeal joint. This cut
// follows the collateral ligaments. The extensor tendon lies dorsal
// to it. Measure from the base of the distal phalanx, towards the
// thumb (u) and fingertip (v), in mm.
const psaLabel='PsA · ';
function addPsA(g){
  const [cx,cy]=hW(1,...g.ph[2].P0),a=HRT+g.a;
  NEW(add('Distal interphalangeal joint',EL(cx,cy-1,7,7,0,1),0,psaJoint,
    {cx,cy,a:g.a,c:cos(a),s:sin(a),A:g.ph[1].sh,B:g.ph[2].sh,path:'psoriasis'}))
}
// Vascular granulation tissue crossing the radial edge of the middle
// phalanx into the marrow. A few trabeculae survive at the deep front.
function psaErosion(u,v){
  const d=sMax(0.72-hyp(0.93*(u-3.01),v+2.99),0.42-hyp(u-2.69,v+3.59),0.19);
  return sMax(d,0.4-hyp(u-3.12,(v+2.39)*0.8),0.16)
}
// A buttress on the distal phalanx. Branches of immature bone extend
// along the insertion and leave vascular channels between them.
function psaSpicules(u,v,dB,noise){
  const root=0.112-mx(0,dB)+noise*0.54-0.195*(v-2.07)*(v-2.07),
    q=u+0.064*sin(8*v+1)+noise*0.39,
    stem=0.156-hyp(q-3.86-0.18*(v-1.67),0.17*(v-1.81)),
    arm=0.132-hyp(q-4.09+0.29*(v-1.32),0.166*(v-1.43)),
    spur=0.117-hyp(q-4.2+0.079*(v-2.54),0.185*(v-2.51)),
    bridge=0.101-hyp(0.32*(u-4.02),v-1.93+0.47*(u-4.02));
  return sMax(root,sMax(sMax(arm,stem,0.11),sMax(bridge,spur,0.11),0.08)+noise,0.1)
}
function psaBone(x,y,px,d){
  const w=det(px,1.3,5),seam=sstep(14,5,d+4*speck(x/45,y/42));
  oE=1.19-0.36*seam+0.082*speck(y/53,x/45);oH=0.177-0.09*seam;
  gLab=psaLabel+(seam>0.5?'osteoid':'new woven bone');
  if(!w)return;
  oE+=w*(0.092+0.12*speck(x/4,y/4)+0.18*(fibTex(x,y)-0.5));
  oH-=0.044*w;
  voro(x,y,18.2,0.89,15720);
  if(vF>6||d<7||h2(vI,vJ,15721)>0.81)return;
  const r=mn(5,cellInr(vI,vJ,18.2,0.89,15720)),a=PI*h2(vI,vJ,15722),
    u=vDx*cos(a)+vDy*sin(a),v=vDy*cos(a)-vDx*sin(a);
  if((px<CELL_PX||cellTry)&&!cellAsk(vI,vJ,15720,vDx,vDy,r,r/1.49,cos(a),sin(a)))return;
  const f=w*aa(r-hyp(u,v*1.49),px);
  oE=mix(oE,0.146,f);oH=mix(oH,nucl(u,v,r*0.68,r*0.41,1,0,px,1.96,0.34),f);
  if(f>0.5)gLab=psaLabel+'osteocyte'
}
// The lip of the erosion is scalloped by the resorbing cells. Leave
// the last few microns of the cortex free of cut osteocyte profiles.
function psaBay(x,y,px,draw){
  const left=x<327791,dx=x-(left?327752:327832),dy=y-(left?957641:957651),
    a=left?-0.108:0.419,c=cos(a),s=sin(a),i=left?31:94,
    along=dx*c+dy*s,across=dy*c-dx*s,width=left?22:18,height=left?12:10,
    oc=height*(1-hyp(along/width,across/height-0.42))+0.75*speck(x/3,y/3);
  if(draw&&oc>0)bayOsteoclast(x,y,px,1,i,17,along,across,width,height,psaLabel);
  return oc
}
function psaJoint(x,y,px,dist,o){
  if(px>=390)return false;
  const X=x/1000,Y=y/1000,u=(X-o.cx)*o.c-(Y-o.cy)*o.s,v=(X-o.cx)*o.s+(Y-o.cy)*o.c;
  if(abs(u)>5.4||abs(u)<1.7||v< -4.8||v>4.2)return false;
  const A=sdf(o.A,X,Y),B=sdf(o.B,X,Y),S=A+B,d=mn(A,B),
    noise=0.64*raRagged(x,y),radial=u>0;
  if(radial&&v< -1.6){
    let cut=psaErosion(u,v)+noise;
    if(px<CELL_PX&&cut> -0.22)cellEdge=true;
    if(A< -0.35&&cut> -0.22){
      if(trabN(x,y)<0.07)cut-=0.175;
      else if(cut<0.052){
        voro(x,y,78,0.9,36);
        const a=u-(o.c*vDx-o.s*vDy)/1000,b=v-(o.s*vDx+o.c*vDy)/1000;
        if(psaErosion(a,b)+0.64*raRagged(x-vDx,y-vDy)> -0.051)cut=mx(cut,0.015)
      }
    }
    const lip=px<14&&abs(x-327780)<180&&abs(y-957645)<132,
      bay=lip?psaBay(x,y,px,true):-100;
    if(bay>0)return;
    if(px<5&&A< -0.073&&A> -0.275&&cut<=0&&(cut> -0.023||bay> -15)){
      voro(x,y,24,0.76,1133);
      const a=u-(o.c*vDx-o.s*vDy)/1000,b=v-(o.s*vDx+o.c*vDy)/1000,
        cx=x-vDx,cy=y-vDy;
      if(vF<6&&(psaErosion(a,b)+0.64*raRagged(cx,cy)> -0.009||psaBay(cx,cy,px,false)> -7)){
        oH=0.1;oE=1.135;gLab='Cortical bone';gOrg='Middle phalanx of the index finger';return
      }
    }
    if(cut>0){
      synovialStroma(x,y,px,100,1,true,mn(cut*1000,-bay),true);
      if(A<0.08||S<2.76)gLab=psaLabel+'marginal erosion';
      return
    }
  }
  if(radial&&v>0&&B> -0.07&&B<1.6){
    const bone=psaSpicules(u,v,B,noise);
    // At the root replace the periosteum right down to old cortex.
    if(bone>0&&(B>0||S>=HJC))return psaBone(x,y,px,bone*1000);
    // Strands of inflammatory cells separate surviving collagen
    // bundles. Continue the ligament's fibre coordinates into them.
    if(B>0&&S>=HJC){
      const zone=1-hyp((u-4.02)/0.68,(v-1.61)/1.68)+1.67*noise,
        weight=sstep(-0.05,0.34,zone)*sstep(0.17,0.59,v)*sstep(HJC+1.6,HJC+1.15,S),
        f=mx(weight*0.69,sstep(-0.147,-0.01,bone))*sstep(3.51,3.07,v);
      if(f>0){
        if(S>=HJC+1.6){
          // A short periosteal cuff on the side facing subcutaneous fat.
          if(bone< -0.057)return false;
          gLab=psaLabel+'enthesitis';fibro(x,y,px,0.68,15723);return
        }
        synovialStroma(x,y,px,100,0.67,true,-bone*1000,true,f);
        if(f<1){
          const n=synNuc,h=oH-n,e=oE;oH=oE=0;
          fLoc(HF,1,X,Y);
          ligamentT((hU*sin(o.a)+hV*cos(o.a))*1000,(S-HJC)*500,px,B,'Collateral ligament');
          oH=mix(oH,h,f)+n;oE=mix(oE,e,f);oR*=f
        }
        if(f>0.18)gLab=psaLabel+'enthesitis';
        return
      }
    }
  }
  // The same cartilage boundary as hJoint. Preserve the central
  // surfaces and leave fluid between the folds and cartilage.
  if(S>HJC||S<=HJ1)return false;
  const gap=d-0.5*HJT(S);
  if(gap<=0)return false;
  const cleft=mx(0.03,(radial?0.092:0.117)+noise+0.049*speck(x/114,y/143)),
    fold=sMax(gap-cleft,(S-HJC+0.45)*0.5,0.064);
  if(fold<=0){gLab='Joint cavity';oE=0.023;return}
  synovialStroma(x,y,px,1000*fold,0,true,1000*mn(d,fold),true)
}
