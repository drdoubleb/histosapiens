// Short, curved stacks of erythrocytes in venous blood in myeloma.
// With px=0 test the centre of a free red cell to make room for a
// complete rouleau. The same geometry determines the visible profiles.
function mmCoins(x,y,px,o){
  if(voro(x,y,28,0.34,4920)>17)return 0;
  const i=vI,j=vJ,h=hi(i,j,4921);
  if((h&255)<34)return 0;
  // Leave a rim of freely dispersed erythrocytes beside the intima.
  const X=(x-vDx)/1000,Y=(y-vDy)/1000;
  if(sdf(o.sh,X,Y)>-0.053||o.over&&sdf(o.over.sh,X,Y)*1000<o.w+o.over.w+53)return 0;
  const angle=(h>>>8)&63,C=redAngles[angle+32],S=redAngles[angle],
    u=vDx*C+vDy*S,v=vDy*C-vDx*S,bend=0.038*((h>>>14&255)/255-0.5),
    t=v-bend*u*u,s=u+(2*bend*u+0.32*((h>>>22&31)/31-0.5))*t,
    pitch=2.15+0.69*(h>>>27)/31,
    room=cellInr(i,j,28,0.34,4920)-2,
    n=mn(floor(2*room/pitch),4+floor(9*h2(i,j,4922)));
  if(!px)return abs(s)<0.5*n*pitch+2.15&&abs(t)<5.95;
  // A slight cup and a waist at the central pallor. Adjacent faces
  // nest, and their darker thick rims line both margins of the stack.
  const f=(s+0.038*t*t)/pitch+0.5*n,k=mn(n-1,mx(0,floor(f))),
    seed=hi(i+3*k,j,4923),a=3.4+0.52*((seed&255)/255-0.5),
    z=(t+0.71*((seed>>>8&255)/255-0.5))/a,zz=z*z,
    gap=abs(f-k-0.5)*pitch,r=pitch*(0.437+0.064*zz),
    e=a*(1-abs(z)),l=r-gap,corner=mx(0,1.63-abs(e-l)),
    d=mn(e,l)-corner*corner/(4*1.63),
    m=aa(d,px+0.21);
  if(m>0.47&&px<1.85)gLab='Myeloma · rouleaux';
  return m*(0.775+0.207*sstep(0,0.54,zz)+0.11*(seed>>>24)/255)
}
