// Carcinoma of the male urethra. In the bulb it lines the whole lumen and
// widens it. Below the lamina propria lies erectile tissue, so the cords
// pass between blood sinuses. The tunica albuginea of the bulb holds.
// Widening of the dorsal and ventral walls, in µm, along the frame.
function ucUrethraWide(u,dorsal){
  return dorsal?900*sstep(-5900,-600,u)*sstep(6400,1200,u):500*sstep(-3500,-200,u)*sstep(7300,2400,u)
}
const ucBulbEnds=[-3300,4300,-3000,2200];
// Native surfaces of the lumen in the frame, every 250 µm.
function ucUrethraLumen(o){
  const a=new Float64Array(55),b=new Float64Array(55),sh=o.wall.sh;
  for(let i=0;i<55;i++){
    const u=(i-24)*250,at=v=>sdf(sh,ucX(o,u,v),ucY(o,u,v));
    let v=-1500;
    while(at(v)>=0)v+=20;
    b[i]=v-20*at(v)/(at(v)-at(v-20));
    while(at(v)<0)v+=20;
    a[i]=v-20*at(v)/(at(v)-at(v-20))
  }
  o.near=a;o.far=b;
  o.ends=ucBulbEnds.map((u,i)=>{
    const up=i<2,v=up?ucBulbAt(a,u)+ucUrethraWide(u,true):ucBulbAt(b,u)-ucUrethraWide(u,false);
    ucUrethraNative(o,1000*ucX(o,u,v),1000*ucY(o,u,v),u,up);
    return 1000*sarc(sh,ucNX/1000,ucNY/1000)
  })
}
function ucBulbAt(a,u){const t=mx(0,mn(53.99,u/250+24)),i=t|0;return a[i]+(a[i+1]-a[i])*(t-i)}
function ucBulbUp(o,u,v){return v>(ucBulbAt(o.near,u)+ucBulbAt(o.far,u))/2}
// Room left before the tunica or the perineal membrane, in µm.
function ucBulbRoom(o,X,Y){return mn(-1000*sdf(o.bulb.sh,X,Y)-350,1000*sdf(o.sheet.sh,X,Y))}
// Place in the native tissue. The mucosa moves as a whole. The erectile
// tissue is squeezed between it and the tunica, which keeps its place.
function ucUrethraNative(o,x,y,u,up){
  const X=x/1000,Y=y/1000,f=sdf(o.wall.sh,X,Y),W=ucUrethraWide(u,up),a=1000*f-W-260;
  sdfD(o.wall.sh,X,Y,f);
  let push=W;
  if(a>0)push*=1-sstep(0,1,a/(a+mx(1,ucBulbRoom(o,X,Y))));
  ucNX=x-push*sgX;ucNY=y-push*sgY;ucNG=1000*f-push
}
// The cleft that remains of the lumen, nearer the ventral wall.
function ucBulbSlit(o,u){
  const a=ucBulbAt(o.near,u)+ucUrethraWide(u,true),b=ucBulbAt(o.far,u)-ucUrethraWide(u,false);
  return mix(b,a,0.37+0.17*(vnoise(u/1300,2,9730)-0.5))+230*(vnoise(u/390,6,9731)-0.5)
}
function ucBulbEdge(o,u,up){return up?mn(u-ucBulbEnds[0],ucBulbEnds[1]-u):mn(u-ucBulbEnds[2],ucBulbEnds[3]-u)}
function ucBulbFront(u,up){
  return up?310+1390*exp(-(((u-250)/2550)**4))*(0.84+0.32*vnoise(u/560,1,9732)):170+640*exp(-(((u+500)/1500)**4))*(0.6+0.6*vnoise(u/480,3,9732))
}
function ucUrethraGrow(o){
  const fronds=ucBranches(300,-4300,5400,-1700,2300,9733,(u,v,a,b)=>{
      const up=v>ucBulbSlit(o,u),t=-o.depth(u,v),low=t<440;
      if(t<135||up!==ucBulbUp(o,u,v)&&!low&&t<300||abs(v-ucBulbSlit(o,u))<175||ucBulbEdge(o,u,up)<620-0.5*mx(0,t-600))return null;
      return {u,v,rank:low?0:1000+t,kin:up?1:2,r:low?22+30*a:8+16*a*a+(b>0.84?20:0),
        root:{u:u*0.97+20,v:up?v+t+70:v-t-70,r:38+34*b},alone:!low&&a<0.14}
    }),
    share=(u,v)=>o.depth(u,v)/ucBulbFront(u+0.62*ucDrift(v,9734),ucBulbUp(o,u,v)),
    room=(u,v)=>ucBulbRoom(o,ucX(o,u,v),ucY(o,u,v)),
    nests=ucBranches(262,-4000,4600,-3100,3700,9735,(u,v,a,b)=>{
      const g=o.depth(u,v),q=share(u,v),up=ucBulbUp(o,u,v);
      if(g<105||q>0.97||ucBulbEdge(o,u,up)<700||room(u,v)<270||b>0.94-0.3*sstep(0.35,1,q))return null;
      return {u,v,rank:g+440*(vnoise(u/520,v/460,9736)-0.5),r:mix(104,42,sstep(0.05,0.95,q))*(0.5+0.8*a),kin:up?1:2,
        alone:b<0.5*sstep(0.2,0.8,q),neck:mix(52,18,sstep(0.05,0.8,q)),root:g<360&&a>0.3?{u,v:up?v-g+36:v+g-36,r:54}:null}
    }),
    cords=ucBranches(118,-4000,4600,-3100,3700,9737,(u,v,a,b)=>{
      const g=o.depth(u,v),q=share(u,v),up=ucBulbUp(o,u,v);
      if(g<170||q>1.06||ucBulbEdge(o,u,up)<760||room(u,v)<190||b>0.16+0.42*sstep(0.35,0.95,q)*vnoise(u/440,v/410,9738))return null;
      return {u,v,rank:g+410*(vnoise(u/290,v/260,9739)-0.5),r:7+23*a*a,neck:6+8*b,kin:up?1:2,alone:a>0.62}
    });
  o.fronds=sccNestGrid(fronds,-4700,5700,2500,14,-1900,250);
  o.nests=sccNestGrid(nests.concat(cords),-4300,4900,3900,9,-3300)
}
// Native tissue at the place found above. near is the distance in µm to the
// closest cells. The sinuses keep back from them as they do from the lining.
function ucBulbTissue(x,y,px,o,near,all){
  const X=ucNX/1000,Y=ucNY/1000,d=sdf(o.duct.sh,X,Y);
  if(d<o.duct.ext){gOrg=o.duct.name;if(o.duct.fn(ucNX,ucNY,px,d,o.duct)!==false)return}
  gOrg='Urethra';
  if(o.wall.fn(ucNX,ucNY,px,ucNG/1000,o.wall)!==false)return;
  gOrg=o.bulb.name;
  // Sinuses keep clear of the tumor, whose own stroma replaces the trabeculae.
  if(all&&near<44)return;
  const u=ucNG-260,w=ucNX> -58000?sMin(u,1000*d-114,180):u;
  cavernous(ucNX,ucNY,px,'Corpus spongiosum',mn(mn(ucBulbRoom(o,X,Y),w),near-44),x,y)
}
function ucUrethra(x,y,px,d,o){
  if(!o.near)ucUrethraLumen(o);
  ucFrame(o,x,y);
  const u=ucU,v=ucV,X=x/1000,Y=y/1000;
  if(u< -5900||u>7300)return false;
  const up=ucBulbUp(o,u,v),W=ucUrethraWide(u,up),D=1000*sdf(o.wall.sh,X,Y),g=D-W;
  if(g>0&&ucBulbRoom(o,X,Y)<=0||D>4200)return false;
  const q=ucBulbEdge(o,u,up);
  if(W<0.5&&q< -900)return false;
  ucUrethraNative(o,x,y,u,up);
  gOrg='Spongy urethra';
  if(q>=0||g<0){
    let own=true;
    if(g>=0&&g<40&&q<420){
      const c=(floor(1000*sarc(o.wall.sh,ucNX/1000,ucNY/1000)/6.25)+0.5)*6.25,k=up?0:2;
      own=mn(abs(c-o.ends[k]),abs(c-o.ends[k+1]))>330
    }
    if(own){
      const e=ucPaint(o,u,v,px,g,q);
      if(e>0&&g>260)gOrg=o.bulb.name;
      if(e>0||e!==e||g<0)return;
      ucBulbTissue(x,y,px,o,-e,ucTakes(o,u,v,px,e,g,q)===1);
      if(gLab!=='Vascular sinus'&&gLab!=='Sinusoidal endothelium')
        ucReact(o,u,v,px,e,g);
      return
    }
  }
  if(g<0){gLab='Lumen';return}
  ucBulbTissue(x,y,px,o,1e3)
}
// Carcinoma in situ of the prostatic urethra. It turns into one duct and
// runs down it, within the duct's own outline, to a sharp border with the
// normal epithelium. The stroma around it is unchanged.
const ucProA=117050,ucProB=120850,ucProEnd=-37760;
let ucPrG=0,ucPrBase=0,ucPrT=0,ucPrQ=0,ucPrDuct=false;
// Depth from the lumen, depth of the basement membrane, thickness of the
// tumor and distance from its nearest end. This follows prostaticDuct().
function ucProPlace(o,x,y){
  const X=x/1000,Y=y/1000,b=o.tree,u=1000*sdf(o.wall.sh,X,Y),
    f=X<b.x0+0.3||X>-37.2?9:ductDistance(b,X,Y);
  ucPrDuct=false;ucPrG=u;ucPrBase=64;
  if(abs(f)<=0.27){
    let g=1000*f,delta=u-g,uro=0;
    if(abs(X-b.x)<0.66&&abs(Y-b.y)<0.66){
      if(delta>= -160){
        g=sMin(g,u,160);
        if(g>0)g/=sqrt(0.5+0.5*c01(abs(delta)/160)**2);
        uro=sstep(410,120,delta)
      }else{g=u;delta=-1e3;uro=1}
    }
    ucPrDuct=delta>0;ucPrG=g;ucPrBase=24+40*uro
  }
  ucPrT=82+42*vnoise(x/210,y/190,9741)+16*(vnoise(x/53,y/57,9742)-0.5);
  if(ucPrDuct){ucPrQ=ucProEnd-x;ucPrT=mix(24,ucPrT,sstep(-20,330,ucPrQ+70*(vnoise(y/47,2,9744)-0.5)))}
  else{const t=1000*sarc(o.wall.sh,X,Y);ucPrQ=mn(t-ucProA,ucProB-t);ucPrT=mix(64,ucPrT,sstep(0,420,ucPrQ))}
  return ucPrBase-ucPrG
}
function ucProRoom(o,x,y){
  const m=ucProPlace(o,x,y);
  return mn(mn(m,ucPrT-m),0.9*(ucPrQ-(ucPrDuct?7:ucPrG<16?15:9)))
}
// The normal cells of the duct are kept whole. A point belongs to the cell
// with the nearest center.
function ucProNormal(o,x,y){
  const b=o.tree;prDuctNuclei(x,y,1,b);
  let best=1e9,at=0;
  for(const c of b.rows[(floor((y/1000-b.y0)/b.step)*b.cols+floor((x/1000-b.x0)/b.step))&63].cells){
    const q=hyp(x-c.x,y-c.y);if(q<best){best=q;at=c.x}
  }
  return best<14?at>ucProEnd:x>ucProEnd
}
function ucProstatic(x,y,px,d,o){
  if(!o.tree){
    const ducts=o.gland.ducts||(o.gland.ducts=prostaticTrees(true));
    o.tree=ducts.grid[floor(-41.75*4)+floor((897.13-880)*4)*300][0]
  }
  if(1000*sdf(o.wall.sh,x/1000,y/1000)< -260)return false;
  const m=ucProPlace(o,x,y),g=ucPrG,q=ucPrQ,T=ucPrT,duct=ucPrDuct,base=ucPrBase;
  if(q< -14||m< -400)return false;
  gOrg=duct?'Prostatic duct':'Prostatic urethra';
  if(m>=T){
    if(q<0)return false;
    // Dead cells collect in the middle of the duct and crumble at the ends.
    const w=mn(x+41010,-38140-x)+110*(vnoise(x/47,y/41,9743)-0.5)+34*(vnoise(x/13,y/12,9745)-0.5);
    if(duct&&w>0&&m-T>7*vnoise(x/64,y/57,9746)-2){
      geographicNecrosis(x,y,px,T-m,'Urothelial carcinoma in situ · necrotic debris');
      return
    }
    const X=x/1000,Y=y/1000,b=o.tree;
    gLab='Lumen';
    oE+=0.04*(duct&&mx(abs(X-b.x),abs(Y-b.y))>=0.66?1:sstep(0,260,1000*sdf(o.wall.sh,X,Y)));
    return
  }
  if(m>0&&(q>14||!(duct?ucProNormal(o,x,y):ucNormalCell(1000*sarc(o.wall.sh,x/1000,y/1000),g,s=>mn(s-ucProA,ucProB-s))))){
    const e=ucScallop(x,y,mn(m,T-m),0.25);
    ucCells(o,x,y,px,mx(0.5,mn(e,q-10)),ucProRoom,'Urothelial carcinoma in situ'+(duct&&base<50?' · prostatic duct':''),0);
    return
  }
  if(m>0||duct||g>430)return false;
  // Engorged vessels and lymphocytes lie under the surface.
  if(o.wall.fn(x,y,px,g/1000,o.wall)===false)return false;
  gOrg='Prostatic urethra';
  const t=1000*sarc(o.wall.sh,x/1000,y/1000);
  ucInflamed(t,g,px,k=>0.8*sstep(-14,500,mn(k-ucProA,ucProB-k)),(k,z)=>ucProPlace(o,x+0.5*(k-t)+0.87*(z-g),y-0.87*(k-t)+0.5*(z-g)))
}
function addUrethraUC(wall){
  const find=name=>ORG.find(o=>o.name===name&&o.sex===1),duct=find('Bulbourethral duct'),
    o=NEW({name:'Urethra',path:'uc-urethra',ext:0,wall,duct,bulb:find('Bulb of penis'),sheet:find('Perineal membrane'),fn:ucUrethra,sex:1,
      near:null,far:null,ends:null,ox:-59200,oy:912000,ux:0.775,uy:0.632,side:1,uc:3,bed:()=>42,fronds:null,nests:null,grow:ucUrethraGrow,
      depth:(u,v)=>1000*sdf(wall.sh,ucX(o,u,v),ucY(o,u,v))-ucUrethraWide(u,ucBulbUp(o,u,v)),
      edge:(u,v)=>ucBulbEdge(o,u,ucBulbUp(o,u,v)),
      base:()=>38,also:null,
      reach:(u,v,g,q)=>(g<260?140+ucBase(g):60+75*vnoise(u/260,v/230,9740))*sstep(60,600,q),
      lining:(u,v,g)=>mix(38,ucThick(u,v,sstep(640,190,abs(v-ucBulbSlit(o,u)))),ucFull(o.edge(u,v),g)),
      sh:mkShape([-65.5,908.5,-62.5,904.5,-53.6,910.5,-51.3,911.4,-50.5,913.6,-51.5,915.5,-53,920.5,-58,918.5,-63,913.5],0.6,0.2)});
  ORG.splice(ORG.indexOf(duct),0,o)
}
function addProstaticCIS(wall,gland){
  const o=NEW({name:'Prostatic urethra',path:'uc-urethra',ext:0,uc:5,wall,gland,tree:null,fn:ucProstatic,sex:1,
    sh:mkShape([-43.6,899.3,-42.2,894.6,-40.6,894.8,-40.8,896.5,-39,896,-37.4,895,-36.6,895.6,-36.6,897.6,-38.4,897.6,-40.6,898.1,-41.8,897.9,-42.6,899.6],0.6,0.2)});
  ORG.splice(ORG.indexOf(wall),0,o)
}
