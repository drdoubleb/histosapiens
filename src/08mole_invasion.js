// A complete mole with destructive growth into the anterior wall. Use the
// same villous map on both sides of the defect. s follows the placental
// bed, z measures depth from the usual decidual surface, in µm.
function molarBreach(s,z){
  const u=s+420*(vnoise(s/890,z/690,10100)-0.5)+114*sin(z/417),
    v=z+730*(vnoise(s/1260,z/1040,10101)-0.5),
    upper=1590-segD(u,v,-3870,-250,-2950,1990),
    centre=2710-segD(u,v,1070,-2210,380,3040),
    lower=2260-segD(u,v,4210,-2190,6870,3940),
    side=1440-segD(u,v,9200,-630,10710,2070),
    tip=970-segD(u,v,2010,2630,3320,5200);
  let d=-sMin(sMin(-upper,-centre,1420),sMin(-lower,-side,1540),1260);
  d=-sMin(-d,-tip,690);
  // Oblique cuts through fascicles isolated by the advancing lobules.
  if(v>700){
    d=sMin(d,segD(u,v,-1470,1610,-2190,2460)-268,170);
    d=sMin(d,segD(u,v,2030,3890,2990,3120)-242,160);
    d=sMin(d,segD(u,v,5030,2430,6130,3720)-343,200);
    d=sMin(d,segD(u,v,7990,1480,9290,2260)-183,180)
  }
  return d+320*(vnoise(s/320,z/270,10102)-0.5)+86*(vnoise(s/81,z/67,10103)-0.5)
    +29*(vnoise(s/25,z/22,10104)-0.5)
}

// Villi carry their mantle and cisterns into the wall. Between them the
// implantation-site cells abut muscle or give way to hemorrhage, fibrin
// and necrotic debris. Keep islands of viable villous stroma in the bed.
function invadingMole(x,y,px,depth,z){
  const patch=vnoise(x/940,y/818,10105),fine=vnoise(x/176,y/138,10106),
    damage=1440*(patch-0.63)+451*(fine-0.51)+66*(vnoise(x/35,y/44,10107)-0.5)-mx(0,970-z),
    tongue=630*(vnoise(x/391,y/308,10108)-0.43)+143*(fine-0.5)-depth-mx(0,520-z),
    room=mn(depth,-mx(damage,tongue));
  if(damage>0){
    if(vnoise(x/547,y/692,10109)+0.29*(fine-0.5)>0.58){
      geographicNecrosis(x,y,px,-damage,'Invasive mole · necrosis')
    }else{
      blood(x,y,px);gLab='Invasive mole · hemorrhage'
    }
  }else if(tongue>0){
    placentalCells(x,y,px,true,mn(depth,tongue));
    gLab='Invasive mole · implantation-site trophoblast'
  }else{
    gOrg='Placenta';
    // Blood can extend between adjacent villi beyond the main clots.
    const clot=z>200&&damage> -307+123*(fine-0.5);
    molarVilli(x,y,px,room,false,clot);
    if(z>0){
      if(gLab==='Intervillous space'&&room<53*patch+16*fine){
        trophoblastFibrin(x,y,px,false);gLab='Fibrin'
      }
      gLab='Invasive mole · '+gLab
    }
  }
}
