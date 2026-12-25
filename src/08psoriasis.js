// Three sections through plaques. Use native skin depth (µm) with a
// different stretch of the ridge and scale pattern at each site. The
// outer knee and lateral elbow are in the cut, the patella and
// olecranon are not.
const PS_SK='Psoriasis · ';
function psExtent(t){return sstep(gWs.radius,gWs.radius-1200,abs(t-gWs.phase))}
function psScale(t){return 39+42*skinNoise(t/252,1,15600)+12*skinNoise(t/53,2,15600)+5*skinNoise(t/22,3,15600)}
function psLift(t){return 48+57*skinNoise(t/410,4,15600)+18*skinNoise(t/83,5,15600)}
function psSite(x0,x1,cy,radius,phase){
  return {x0,x1,y0:cy-radius/1000,y1:cy+radius/1000,offset:cy*1000-phase,radius,phase,wall:psWall,
    relief(X,Y,dB){
      if(dB< -0.61||dB>0.235)return null;
      const v=1000*(Y-cy),w=sstep(radius,radius-1200,abs(v)),t=v+phase;
      return w?dB-w*(psLift(t)+psScale(t)-16)/1000:null
    }}
}
const PSORIASIS_SKIN=[psSite(145,149,1264,8550,0),psSite(-149,-145,1261,6840,26310),
  psSite(250,256,605,5560,-23188)];
function psWall(x,y,px,dB){
  const t=y-gWs.offset,d=-1000*sdf(S.body,x/1000,y/1000),
    w=psExtent(t),a=mx(0,mix(-1000*dB*(1-0.39*w),d,sstep(278,580,d)));
  skHk=psPlaque;skJz=1;plaqueLoad=w;
  skin(x,y,px,a,x/1000,y/1000,0,S.body,2300);
  skHk=null;plaqueLoad=0;
  // Meet the original granular and basal rows on the same papillae as
  // the scale thins out. Both fields share the same follicular openings.
  if(w<0.24){
    const f=sstep(0,0.24,w),H=oH,E=oE,R=oR,Y=oY,K=oK,lab=gLab;
    oH=oE=oR=oY=oK=0;
    skin(x,y,px,a,x/1000,y/1000,0,S.body,2300);
    oH=mix(oH,H,f);oE=mix(oE,E,f);oR=mix(oR,R,f);oY=mix(oY,Y,f);oK=mix(oK,K,f);
    if(f>0.5)gLab=lab
  }
  skJz=0
}
// A shared depth band still gives a psoriasiform silhouette. Vary the
// shoulders and the club at each end, with a few shorter intervening
// ridges. Both arms of each capillary loop follow the same bent axis.
function psRidge(i,u,z){
  const type=h2(i,4,15601),depth=232+129*h2(i,1,15601)-(type<0.13?78:0),
    bulb=sstep(55,depth-40,z),
    width=46+32*h2(i,2,15601)+(10+26*type)*bulb,
    drift=(h2(i,3,15601)-0.5)*0.23*z+9*sin(z/57+i)*bulb;
  return sMin(width-abs(u-drift),depth-z+0.16*u*sin(i*19),91+49*type)
}
function psAxis(t,z){
  // The depth-dependent shear leans whole groups of rete. Broader
  // waves bunch some together and spread the next few apart.
  const shift=92*(vnoise(t/310,z/245,15602)-0.5)+25*(vnoise(t/94,z/91,15603)-0.5)
    +5*(vnoise(t/31,z/35,15604)-0.5)+64*sin((t+3800)/414)+0.116*z*sin(t/466);
  return (t+shift)/227
}
function psTip(t,i){return 20+48*h2(i,1,15605)+11*(skinNoise(t/43,1,15606)-0.5)}
function psJunction(q,z,tip){
  const i=Math.round(q),u=(q-i)*227,
    a=psRidge(i-1,u+113.5,z),b=psRidge(i,u-113.5,z);
  return sMax(tip-z,mx(a,b),56)
}
// The same cell-centre test works on either side and at the sloping elbow.
function psCellDepth(x,y,t){
  return -1000*sdf(S.body,x/1000,y/1000)+psExtent(t)*psLift(t)-16
}
function psPlaque(x,y,px,dep,cuff=-300,turn=1000){
  const t=y-gWs.offset,w=psExtent(t),d=-1000*sdf(S.body,x/1000,y/1000);
  if(d>505||!w)return false;
  const z=d+w*psLift(t)-16;
  if(z<0){psKeratin(x,y,px,t,z,mix(16,psScale(t),w));return true}
  const q=psAxis(t,z),i=Math.round(q),u=(q-i)*227,tip=psTip(t,i);
  let edge=psJunction(q,z,tip);
  if(w<1){
    const X=x/1000,Y=y/1000,j=skinProfile(sarc(S.body,X,Y)*1000,Y,0,false,px);
    edge=mix(j-skSC-z,edge,sstep(0.13,1,w))
  }
  edge=sMax(edge,cuff,38);
  if(edge>0){
    psAcanthosis(px,t,z,edge,tip,w,turn);
    if(cuff>0&&turn<76)gLab='Infundibulum';
    return true
  }
  const vessel=w>0.5&&abs(u)<55?psLoop(x,y,px,i,u,z-tip,edge):100;
  if(vessel<=0)return true;
  const room=mn(-edge,vessel);
  // Edema and a perivascular infiltrate leave the papillae much paler
  // between the crowded rete. Fade into the same deep dermal collagen.
  const infl=w*sstep(475,296,z),pool=vnoise(t/110,z/96,15607),
    amt=mix(0.74,0.37,infl);
  fibro(x,y,px,amt,219);
  if(room<11)oH=mix(FIBH,oH,sstep(1,11,room));
  gLab=infl>0.56?PS_SK+'dermal papilla':d<222?'Papillary dermis':'Reticular dermis';
  if(infl>0){
    const chance=infl*sstep(1,12,-edge)*(0.052+0.497*sstep(0.22,0.83,pool)),f=det(px,1.4,5);
    oH+=chance*0.46*(1-f);
    if(f&&room>1){
      voro(x,y,10.6,0.78,15608);
      if(vF<4.4){
        const i=vI,j=vJ,dx=vDx,dy=vDy;
        const tc=t-dy,zc=psCellDepth(x-dx,y-dy,tc),cluster=vnoise(tc/110,zc/96,15607);
        if(h2(i,j,15609)<w*sstep(475,296,zc)*(0.06+0.56*sstep(0.22,0.83,cluster))){
          // Test a whole lymphocyte against the capillary and the ridge,
          // and leave room for the dermal spindle at the cell centre.
          if(room<13&&w===1){
            const qc=psAxis(tc,zc),ic=Math.round(qc),tipc=psTip(tc,ic),
              ec=psJunction(qc,zc,tipc);
            if(ec> -5||psLoop(x,y,px,ic,(qc-ic)*227,zc-tipc,ec,true)<5)return true
          }
          voro(x-dx,y-dy,36,0.9,909);
          if(vF<9.8&&h2(vI,vJ,910)<0.45)return true;
          const a=mn(cellInr(i,j,10.6,0.78,15608)-0.21,2.7+0.9*h2(i,j,15610));
          const h=nucl(dx,dy,a,a*0.94,1,0,px,2.36,0.14);
          oH=mx(oH,h*f*sstep(1,6,room));if(h>1&&room>3)gLab=PS_SK+'lymphocyte'
        }
      }
    }
  }
  return true
}
function psAcanthosis(px,t,z,edge,tip,w,turn){
  const f=det(px,1.8,6),base=sstep(26,4,edge),upper=sstep(37,0,z);
  gLab=PS_SK+(tip<51&&z<tip&&edge+z<tip+8?'thin suprapapillary plate':'elongated rete ridge');
  oH=mix(0.358+0.096*base,0.18+0.07*base,f);oE=0.441+0.069*f;
  if(!f)return;
  // Spinous cells flatten towards the scale. Under parakeratosis
  // keratinocytes mature without the usual band of keratohyalin.
  const v=z+20*z/(22+z);
  voro3(t,v,10.7,0.8,15611);
  const gap=(vF2-vF)*0.5;
  oE+=f*(0.07*(h2(vI,vJ,15612)-0.5)-0.31*line(gap,0.46,px));
  if(vF<3.6+px*0.5){
    const h=h2(vI,vJ,15613),r=mn(cellInr(vI,vJ,10.7,0.8,15611)-0.16,2.9+0.45*h);
    // Keep the entire nucleus on the epithelial side of the junction.
    if(w===1&&turn>117&&(edge<10||z<9)){
      const tc=t-vDx,vc=v-vDy,zc=(vc-42+sqrt((vc-42)*(vc-42)+88*vc))/2,
        qc=psAxis(tc,zc);
      if(zc<1.5||psJunction(qc,zc,psTip(tc,Math.round(qc)))<r)return
    }
    oH+=sstep(0,1.6,edge)*sstep(0,3.7,mn(z,turn))*f*nucl(vDx,vDy,r*(1-0.11*base),r*(0.98-0.18*upper),1,0,px,1.9+0.27*base,0.29+0.34*h)
  }
  if(w<0.55&&z<5)oH+=0.29*sstep(0.55,0,w)
}
// Some tortuous loops appear end on, others turn near the tip of the
// papilla and bring red cells within a few cell layers of the scale.
function psLoop(x,y,px,i,u,v,edge,check=false){
  if(v<2||v>280)return 100;
  const bend=8*sin(v/23+6*h2(i,2,15614))+4*sin(v/11+i),
    p=u+bend,r=7+3*h2(i,3,15614)+1.55*sin(v/19+i),
    arm=14+2.5*sin(i+v/34),b=v-(34+20*h2(i,5,15614)),
    long=h2(i,4,15614)<0.56,
    limit=83+123*h2(i,p>0?6:7,15614),
    lumen=long?hyp(abs(hyp(p,mn(0,b))-arm),mx(v-limit,0))-r:
      hyp(p-6,b*0.83)-r,
    d=sMax(lumen,edge+4,5);
  if(check||d>2.3)return d-2.3;
  const f=det(px,1.4,6);
  gLab=PS_SK+'dilated capillary';
  if(d>0){
    const k=p< -arm?0:p<0?1:p<arm?2:3,
      j=v/29+h2(i,k,15624),a=floor(j),s=29*(j-a-0.3-0.4*h2(a,i*4+k,15625));
    oE=0.36;oH=0.17+f*nucl(d-1.1,s,1.16,4.6,1,0,px,1.9,0.24)
  }else{
    oE=0.093;oR=mix(0.48,f?1.25*rbcM(x,y,px,15615,0.86):0,f)
  }
  return 0
}
function psKeratin(x,y,px,t,z,sc){
  // Stacked, locally separating flakes with thin retained nuclei. The
  // aggregates are embedded in the scale, above the living cells.
  const f=det(px,0.9,4),k=-z/sc,layer=z+3.4*sin(t/47+z/16)+1.8*sin(t/19+z/11);
  gLab=PS_SK+'parakeratosis';oH=0.142;oE=0.705;
  if(f){
    const q=layer+1.6*speck(t/33,layer/12),fade=0.5+0.5*speck(t/80,layer/14),
      fissure=line(abs(q-11*Math.round(q/11)),1.1+1.8*fade,px)*sstep(0.18,0.85,k)*sstep(0.36,0.65,fade);
    oE+=f*(0.085+0.17*speck(t/28,layer/3)-0.7*fissure);
    voro(t,3.1*q,14,0.82,15616);
    const a=mn(cellInr(vI,vJ,14,0.82,15616)-0.24,3.5+1.75*h2(vI,vJ,15617));
    const n=h2(vI,vJ,15618)<0.75&&vF<5.7?nucl(vDx,vDy,a,0.62*a,1,0,px,1.68,0.18):0;
    oH+=f*(n*(1-fissure)-0.072)
  }
  const i=Math.round(t/1530),a=t-i*1530-(h2(i,0,15619)-0.5)*740,
    b=z+sc*0.47+0.07*a;
  if(abs(a)>69||abs(b)>24||sc<39)return;
  const weight=sstep(1.2,0.73,hyp(a/53,b/16)+0.19*(vnoise(t/22,z/13,15620)-0.5));
  if(!weight&&hyp(a/53,b/16)>1.48)return;
  const u=det(px,1.44,5);
  oH+=weight*(0.68-0.64*u);oE-=0.18*weight;
  if(u){
    voro(x,y,9.4,0.69,15621);
    const i=vI,j=vJ,dx=vDx,dy=vDy,r=vF,h=h2(i,j,15622);
    // Test the centre once for all lobes of each small neutrophil.
    const tc=t-dy,zc=psCellDepth(x-dx,y-dy,tc),sc0=psScale(tc),
      bc=zc+sc0*0.47+0.07*(a-dy),
      inside=sstep(1.2,0.73,hyp((a-dy)/53,bc/16)+0.19*(vnoise(tc/22,zc/13,15620)-0.5));
    if(h2(i,j,15623)<inside){
      const scale=1.29+0.29*h,E=oE,H=oH;
      oE=oH=0;
      const c=leuko(scale*dx,scale*dy,scale*r,px*scale,h*0.59);
      oE=E*(1-c*u)+(oE+0.22*c)*u;oH=H*(1-c*u)+oH*u;
      if(c>0.5)gLab=PS_SK+'Munro microabscess'
    }
  }
  if(weight>0.34)gLab=PS_SK+'Munro microabscess'
}
