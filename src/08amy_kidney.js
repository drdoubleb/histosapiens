// Deposits begin in parts of the mesangium and extend into the walls
// of the glomerular capillaries. Different tufts show different loads.
function amyKidneyGrade(i,j){return h2(i,j,4631)}
function amyKidneyField(x,y,r,u,v){
  return 0.58*(0.55-hyp(u,v*glFlat)/r)+1.32*(0.5-vnoise(x/39,y/36,4632))+0.36*(0.5-vnoise(x/14,y/16,4633))
}
function amyKidneyTuft(x,y,px,w,u,v,room,i,j,mes,f,z,field,centre){
  const load=amyKidneyGrade(glI,glJ),avg=0.025+0.84*sstep(0,1,load);
  if(px>=3)gLab='Amyloid · glomerular deposits';
  if(!w){
    oE+=0.38;oH+=0.15;oR+=0.038;
    amyloidDeposit(x,y,px,avg);return
  }
  // Decide whether to retain a cell or loop at its own centre. Draw
  // the larger, confluent deposits in continuous tissue coordinates.
  const n=load-0.64+centre,a=load-0.64+field;
  let E=0.5+0.15*mes,H=0.092,N=0,red=0,m=sstep(-0.09,0.11,a),inWall=false;
  if(room>4.35&&mes+0.46*z>0.02&&n<0.32+0.23*f){
    // An eccentric cuff narrows the existing profile. Keep the nucleus
    // at the luminal edge and leave an opening even in thick cuffs.
    const c=sstep(-0.21,0.49,n+load*0.16),
      A=mn(room,5.5+2.46*f)-0.62,B=A*(0.62+0.35*z),
      d=B*(1-hyp(u/A,v/B))+0.37*speck(x*0.35,y*0.35),
      k0=c*B*(0.36+0.15*z),k=k0+c*B*(0.13*u/A-0.075*v/B),
      open=aa(d-k,px+0.5),wall=line(d-k+0.18,0.41,px+0.38);
    if(f<0.7)
      N=nucl(u,v-B+0.97+k0,mn(3.35,A*0.79),1.41+0.4*z,1,0,px,1.79,0.25);
    else if(room>5.65&&n<0.22)
      N=nucl(u,v-room+2.53,3.12,2.48,1,0,px,1.78,0.52);
    const lumen=open*(1-c01(N*1.4));
    if(h2(i,j,91)<0.42&&B-k0>3.4)
      red=1.42*lumen*redCut(u,v+0.86,px,mn(3.35,B-k0-0.9),hi(i,j,92),0.93);
    E+=0.49*wall-0.456*lumen;H+=0.039*wall-0.065*lumen;
    const cuff=aa(d+0.56,px+0.41)*sstep(0,1,k);
    m=mx(m,cuff)*(1-open);
    inWall=d> -0.46;
    if(px<3&&inWall)gLab=lumen>0.45?'Glomerular capillary':'Glomerular capillary wall'
  }else if(room>2.4&&n<0.01+0.15*z){
    const pair=room>6.6&&z<0.31&&n< -0.14;
    const radius=mn(room,2.85+0.58*z);
    N=nucl(pair?abs(u)-3.43:u,v,radius,radius*(0.72+0.23*f),1,0,px,1.98,0.31);
    E+=0.065;H+=0.034;
    if(px<3&&vF<room)gLab='Mesangium'
  }
  m*=1-c01(1.46*N);
  if(px<3&&m>0.5)gLab=inWall?'Amyloid · capillary wall deposit':
    load>0.82?'Amyloid · confluent deposits':'Amyloid · mesangial deposit';
  oE+=mix(0.38,E,w);oH+=mix(0.15,H+N,w);oR+=mix(0.038,red,w);
  amyloidDeposit(x,y,px,mix(avg,m,w))
}
