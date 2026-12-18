// The coronal cut brings both atrial nodes into view. The head of the sinus
// node lies at the lateral caval junction. Its tail follows the atrial wall.
// On the septal side the compact AV node leads into the penetrating bundle.
// The distal axis passes behind the projected outflow tract and out of view.
function cardiacConduction(){
  const art=NEW(add('Sinus node artery',EL(-30.52,414.12,0.29,0.246,-0.58,1,true),0.085,vessel,{w:85,art:true,xs:true}));
  const sa=ST([[-28.22,411.63],[-29.42,412.76],[-30.52,414.12],[-32.21,416.25],[-33.58,418.7],[-34.48,421.44],[-34.84,423.44]],
    radS([0.26,0.67,0.82,0.68,0.51,0.32,0.11]),1,true,true);
  NEW(add('Sinoatrial node',sa,0,nodalTissue,{sinus:true,artery:art.sh}));
  const av=ST([[-10.56,433.19],[-11.15,434.9],[-12.13,436.69],[-12.87,438.15],[-12.66,439.34],[-12.46,440.19],[-12.56,441.42],[-12.72,442.63]],
    radS([0.25,0.63,0.89,0.71,0.48,0.42,0.36,0.23]),1,true,true);
  NEW(add('Atrioventricular node',av,0,nodalTissue));
  NEW(add('Heart',SP([[-13.63,439.12],[-12.75,439.47],[-11.52,438.85],[-11.83,440.27],[-12.23,442.2],[-12.84,445.18],[-13.33,442.81],[-13.62,441.32]],1,true,0.1),0,centralFibrousBody));
}
// Fibrous continuity between the aortic root and the anterior mitral leaflet.
function mitralCurtain(x,y,px,d,o){
  gLab='Aortomitral curtain';fibroL(x*o.u+y*o.v,y*o.u-x*o.v,px,0.76)
}
function centralFibrousBody(x,y,px){
  gLab='Central fibrous body';fibroL(y,x,px,0.64)
}
// Short interlacing cords of pale, narrow myocytes in collagen. In the
// penetrating His bundle the cords are wider and run together lengthwise.
function nodalTissue(x,y,px,d,o){
  const sa=o.sinus,his=sa?0:sstep(438930,439780,y);
  const rim=(1-his)*sstep(-205,-25,d*1000+75*(vnoise(x/115,y/120,1821)-0.5));
  if(his>0.5)gOrg='Bundle of His';
  gLab=his>0.5?'Penetrating AV bundle':rim>0.62?'Transitional tissue':sa?'Sinus node tissue':'Compact AV node';
  const mean=(sa?0.421:0.495)+0.14*rim-0.057*his,H=(sa?0.044:0.052)-0.012*his-0.009*rim;
  const cloud=vnoise(x/51,y/77,1822)-0.5;
  if(px>=7){oE+=mean+0.117*cloud*det(px,24,85);oH+=H;return}
  const w=det(px,1.9,7);
  // Bend whole strands, nuclei included. The same coordinates on the two
  // sides of the nodal-bundle junction keep them in register.
  const a=sa?0.54:0.31-0.24*his,fl=1-0.81*his;
  let u=y-a*(x+(sa?31000:12600))+fl*14*(vnoise(x/43,y/64,1823)-0.5);
  let v=x+a*(y-(sa?414000:439310))+(8+39*fl)*(vnoise(x/102,y/71,1824)-0.5)+6*(vnoise(x/26,y/23,1825)-0.5);
  // Short oblique fascicles intermingle at the node. Leave a fine seam
  // of collagen between cords cut in different directions.
  const field=his===1?0:vnoise(x/86,y/54,1829)*(1-his),edge=abs(field-0.58);
  if(field>0.58){const t=u;u=0.43*u+0.903*v;v=0.43*v-0.903*t}
  const b=vnoise(u/74,v/19,1826),stroma=mx(sstep(0.36,0.2,b+0.11*rim+(sa?0:0.1)-0.06*his),sstep(0.04,0,edge));
  const k=floor(v/9),t=v-(k+0.5)*9,q=u/29+h2(k,0,1827),j=floor(q),f=(q-j-0.5)*29;
  const m=t+0.65*sin(u/16+k),h=hi(j,k,1828);
  const width=3.58+0.44*rim+0.45*his-0.55*stroma;
  const cell=aa(width-abs(m),px)*(1-stroma);
  const e=mix(0.38+0.21*speck(u/17,v/2.6),(sa?0.5:0.566)+0.18*rim-0.08*his+0.14*((h&255)/255-0.5),cell);
  let n=0;
  if((h>>>24)<(sa?123:171)-his*43){
    const z=f+((h>>>8&255)/255-0.5)*11;
    if(abs(z)<7){
      const stromal=vnoise((u-z)/74,(v-t)/19,1826)+0.11*rim+(sa?0:0.1)-0.06*his<0.275;
      if(edge>0.005){
        // Ease out over a nuclear width at the outer rim and by the artery.
        const clear=sa?mn(-d*1000,sdf(o.artery,x/1000,y/1000)*1000-85):-d*1000;
        n=sstep(0,6,clear)*sstep(0.005,0.048,edge)*nucl(z,m,stromal?5:3.64+1.14*his,stromal?1.05:2.21,1,0,px,1.68,stromal?0.12:0.5);
        if(w*n>0.52)gLab=stromal?'Fibroblast nucleus':his>0.5?'His bundle myocyte':'Nodal myocyte'
      }
    }
  }
  oE+=mix(mean+0.117*cloud,e+0.13*cloud,w);oH+=mix(H,n,w)
}
