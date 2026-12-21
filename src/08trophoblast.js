// Three independent examples in the lower corpus after pregnancy. Borrow
// the uterine contour, including the same undisturbed canal and serosa.
// Insert only after the ordinary organs have their seeds. The resting
// uterus and other slides never visit a lesion or allocate a new grid.
function addTrophoblastSites(list,uterus){
  const at=list.indexOf(uterus);
  for(const path of ['eps','pstt','ett'])list.splice(at,0,
    {name:'Uterus',path,sex:0,sh:uterus.sh,ext:12.9,uterus,fn:trophoblastSite})
}

function trophoblastSite(x,y,px,d,o){
  // u along the anterior wall, z depth from the endometrial surface.
  const a=x+19450,b=y-849600,u=-0.837*a-0.547*b,z=d*1000;
  if(z<24||abs(u)>14400||!curveAt(o.uterus.cv,x/1000,y/1000)||cvN>=0)return false;
  const kind=o.path;
  if(kind==='ett'){
    const q=hyp(0.69*u,z-5520),margin=4930-q+590*(vnoise(x/1380,y/1670,9720)-0.5)
      +186*(vnoise(x/321,y/242,9721)-0.5)+61*(vnoise(x/88,y/54,9722)-0.5);
    if(margin<0)return false;
    ettNodule(x,y,px,margin);return
  }
  const eps=kind==='eps',height=eps?2950:5320,
    edge=height-hyp(u*(eps?0.288:0.45),z-(eps?3070:5520))
       +920*(vnoise(x/1475,y/1272,9723)-0.5)+370*(vnoise(x/392,y/655,9724)-0.5);
  if(edge< -1340)return false;

  // The vascular reaction is visible in both implantation-site examples.
  // Leave the host around the artery intact between permeating cords.
  if(implantationVessels(x,y,px,kind))return;
  // Broad sheets in PSTT break into tongues between fascicles at the
  // advancing front. In EPS keep those same bundles, and the glands
  // between decidual cells, throughout the bed.
  const along=0.79*x+0.61*y,across=0.61*x-0.79*y,
    wave=across+160*vnoise(x/757,y/726,9725)+39*vnoise(x/114,y/160,9726),
    bundle=vnoise(along/647,wave/199,9727)-0.5,
    cord=vnoise(along/173,wave/58,9728)-0.5,
    small=vnoise(x/31,y/34,9729)-0.5,
    front=edge+1290*bundle+561*cord+114*small;
  if(front<0)return false;
  if(eps){
    // Retain the gland epithelium, openings and spiral arterioles of
    // this very section. Only the intervening stroma is decidualized.
    if(z<3600&&px<30){
      tube(x,y,px,d,o.uterus);
      if(gLab!=='Endometrial stroma'&&gLab!=='Stratum basalis')return;
      oE=oH=0
    }
    const groups=54*bundle+87*cord+61*small+19*vnoise(x/252,y/203,9730)
        -20-16*sstep(3300,5840,z)-19*sstep(680,0,front);
    if(groups>0){trophoblastCells(x,y,px,kind,mn(front,groups*1.65));return}
    if(z>=3600)return false;
    gLab='EPS · decidua';
    placentalCells(x,y,px,false,-groups*2);
    if(px>=30){
      // A few narrow glands persist between decidual cells.
      oH+=0.036;oE-=0.045
    }
    return
  }
  const confluent=sstep(80,3060,front),
    seam=116*bundle+91*cord+32*small+13+90*confluent
        -72*sstep(4700,8200,z)*sstep(0.27,0.75,vnoise(x/1350,y/921,9736));
  if(seam<0)return false;
  const room=mn(front,1.6*seam);
  // Thin intercellular deposits become coarser next to maternal vessels.
  if(vnoise(x/405,y/327,9731)+0.26*cord>0.836){
    trophoblastFibrin(x,y,px,false);return
  }
  trophoblastCells(x,y,px,kind,room)
}

// Maternal channels cut at different angles. Each wall is mapped from a
// patent lumen through a band of fibrinoid to the outer smooth muscle.
// Keep intact media along part of the circumference, especially in EPS.
const SITE_ARTERIES=[
  [-19260,849380,224,0.76,0.65],[-21830,848260,158,0.61,-0.33],
  [-16080,851780,138,0.52,0.8],[-23620,848140,104,0.84,0.5],
  [-19300,850680,94,0.65,-0.92],[-17540,850135,89,0.79,0.34],
  [-14250,853880,133,0.72,-0.64],[-24980,847140,162,0.66,0.24]
];
function implantationVessels(x,y,px,kind){
  for(const row of SITE_ARTERIES){
    const cx=row[0],cy=row[1],r=row[2],dy=y-cy,dx=x-cx;
    if(abs(dx)>r*4||abs(dy)>r*4)continue;
    const f=row[3],s=row[4];
    const c=sqrt(1-s*s),a=f*(c*dx+s*dy),b=c*dy-s*dx,
      R=hyp(a,b),th=atan2(b,a),t=r*th,
      h=R-r*(0.93+0.099*sin(3*th)+0.055*sin(7*th+cx)),
      outside=1.69*r-R+24*sin(th*5)+33*(vnoise(x/82,y/88,9734)-0.5);
    if(outside<=0)continue;
    if(h<0){
      blood(x,y,px);if(gLab==='Blood')gLab='Maternal blood';return true
    }
    if(h<2.4){vsEndothelium(t,h,px);gLab='Maternal endothelium';return true}
    const eps=kind==='eps',q=vnoise(x/73,y/69,9732),
      muscle=0.46*sin(3*th+cy)+0.34*cos(4*th+cx)+0.71*(q-0.5);
    if(muscle>(eps?0.18:0.59)&&outside<r*(0.19+0.46*muscle)){
      smusL(t,h,px);gLab='Maternal artery · residual media';return true
    }
    const gap=0.42*sin(4*th+cx)+q+0.39*(vnoise(x/32,y/34,9733)-0.5)
      +0.47*(0.56-h/r)-(eps?0.53:0.32);
    if(gap>0){
      trophoblastCells(x,y,px,kind,mn(gap*60,mn(h-2.4,outside)));
      gLab=eps?'EPS · mural trophoblast':'PSTT · mural trophoblast'
    }else{
      trophoblastFibrin(x,y,px,false);
      if(eps)gLab='EPS · fibrinoid'
    }
    return true
  }
  return false
}

function trophoblastFibrin(x,y,px,hyaline){
  gLab=hyaline?'ETT · hyaline material':'PSTT · fibrinoid';
  const fine=detL(px,1,13),v=vnoise(x/60,y/46,9737);
  oE+=(hyaline?0.82:0.95)+0.25*(v-0.5)+fine*(0.24*(fibTex(x,y)-0.5)+0.093*speck(x/4,y/4));
  oH+=0.033+0.02*v
}

// Chorionic-type trophoblast forms a circumscribed proliferation of
// cohesive nests. A network of viable cells survives round small vessels
// between irregular zones of necrosis. Pink hyaline material collects at
// nest margins and between groups of viable cells.
function ettNodule(x,y,px,margin){
  const a=x+19260,b=y-849380,
    t=x+174*(vnoise(x/519,y/372,9740)-0.5)+28*(vnoise(x/64,y/71,9741)-0.5),
    u=y+139*(vnoise(x/289,y/432,9742)-0.5)+32*(vnoise(x/78,y/65,9743)-0.5);
  voroB(t,u,535,0.94,9744,39);
  const anchor=hyp(a*0.79,b),fine=vnoise(t/69,u/87,9745)-0.5,
    marginGap=margin-57-64*fine,
    vessel=h2(vI,vJ,9752)<0.38&&hyp(t-vDx+19260,u-vDy-849380)>430,
    central=!vessel||anchor<vF,
    radius=central?anchor:vF,vein=central?64:12+26*h2(vI,vJ,9747);
  if(marginGap>0&&radius<vein){
    vesselRing(x,y,px,central?0.79*a:vDx,central?b:vDy,radius,vein,vein*0.18,9748);
    gLab=radius>0.82*vein?'ETT · small vessel':'Blood in tumor vessel';return
  }
  // Coalescent nests have discontinuous stromal septa. Necrosis crosses
  // these borders in irregular swaths, sparing the viable perivascular rim.
  const coarse=vnoise(t/1190,u/875,9749),mid=vnoise(t/354,u/241,9750),
    dead=mn(marginGap-172,mn(radius-123-58*fine,835*(coarse-0.59)+333*(mid-0.5)+67*fine));
  if(dead>0){
    geographicNecrosis(x,y,px,-dead,'ETT · geographic necrosis');return
  }
  const gap=vBS-12+124*(vnoise(x/633,y/412,9753)-0.5)+27*fine,
    edge=mn(marginGap,mx(gap,216-anchor));
  if(edge<0){
    gLab='ETT · fibrous stroma';fibro(x,y,px,0.51,9746);return
  }
  const rim=mn(edge-11-24*fine,-dead-13-20*fine),
    hyaline=mn(rim,136*(0.792-vnoise(t/119,u/96,9751))-35*fine);
  if(hyaline<0){trophoblastFibrin(x,y,px,true);return}
  trophoblastCells(x,y,px,'ett',mn(hyaline,radius-vein))
}
