// These are cutaways of the slide's fine-scale drawing rules. Coordinates
// are in µm relative to the field centre. Keep the same grid cells in view
// as the spacing changes, and the same cell identities at every step.
function layout(x,y,px,pitch,stage){
  const dot=aa(0.045*pitch-vF,px);
  if(stage===1){
    const grid=mn(abs(x/pitch-Math.round(x/pitch)),abs(y/pitch-Math.round(y/pitch)))*pitch;
    oH=1.9*dot+0.26*line(grid,0.005*pitch,px);
    gLab=dot>0.5?'Seed point':'Grid'
  }else{
    oE=0.09+0.34*h2(vI,vJ,204);
    oH=1.9*dot+1.1*line(vB,0.006*pitch,px);
    gLab=dot>0.5?'Seed point':'Voronoi cell'
  }
}

// thyroid() in 04_tissues_organs.js, away from the capsule and septa.
function thyroidField(p,equation){
  const size=p.spacing,jitter=p.jitter/100;
  // Sample the equation at 256 levels of the cell's random variable.
  // This also validates every possible input before drawing any pixels.
  const heights=Float64Array.from({length:256},(_,i)=>mx(3,mn(30,equation(p.height,i/255))));
  // cellInr's small engine cache assumes a fixed jitter for each grid.
  ciS.fill(-1);
  return function(x,y,px,stage){
    x-=22000*size/235;y+=270000*size/235;
    if(stage<=2){
      unitBorder(x,y,size,jitter,105);
      return layout(x,y,px,size,stage)
    }
    roundUnit(x,y,size,jitter,105,51*size/235);
    const i=vI,j=vJ,h=h2(i,j,106),inr=cellInr(i,j,size,jitter,105);
    // Pull corners back further where the radius exceeds the nearest side.
    const excess=mx(0,vF-inr),depth=vBS-0.6*excess*excess/inr-3.7;
    const angle=atan2(vDy,vDx);
    const wall=heights[floor(256*h)];
    if(depth<0){
      gLab='Interfollicular stroma';
      oE=0.27+0.16*speck(x*0.052+y*0.068,y*0.26-x*0.19);oH=0.05;
      if(stage===4&&vB<3.1){
        gLab='Capillary';oE=0.09;oH=0.01;
        const t=abs(x*vNy-y*vNx)/9,k=floor(t),z=hi(k,0,113);
        if((z&255)<114)oR=1.4*redCut(9*(t-k-0.5)+(h2(k,0,114)-0.5)*1.65,vB,px,2.9,z,0.84);
      }
    }else if(depth<wall){
      // Divide the lining into angular slots. Each one gets one basal nucleus.
      const n=mx(6,Math.round(TAU*(inr*1.12-3.7-wall*0.5)/7.4));
      const t=(angle/TAU+0.5)*n,k=floor(t)%n,f=t-floor(t),arc=TAU*vF/n,seed=i*31+j;
      const shift=(h2(k,seed,91)-0.5)*mn(1.4,0.17*arc);
      const u=(f-0.5)*arc-shift,v=depth-wall*(0.46+0.08*(h2(k,seed,92)-0.5));
      oH=0.14+nucl(v,u,mn(2.9,wall*0.37),mx(0.5,mn(2.85,0.4*arc)),1,0,px,1.79,0.45);
      oE=0.58-0.2*line(mn(f,1-f)*arc,0.32,px)+0.22*line(wall-depth,0.5,px);
      gLab=nM>0.5?'Follicular cell nucleus':'Follicular epithelium'
    }else if(stage===4){
      const density=0.66*h2(i,j,107)+0.34*(1-h);
      const fill=h<0.4?aa(depth-wall-1.5-5*vnoise(cos(angle)*2+i,sin(angle)*2+j,110),px):1;
      oE=mix(0.02,0.42+0.5*density,fill);oH=(0.03+0.05*h)*fill;
      gLab='Colloid'
    }else gLab='Follicle lumen'
  }
}

// fatSeed() and fat() in 01_core.js and 03_tissues_basic.js. Adjust
// the rounding of each corner and the thin rim around the empty vacuole.
function adiposeField(p,equation){
  const size=p.spacing,rim=p.rim;
  const angles=Float64Array.from({length:256},(_,i)=>equation(i/255,PI)%TAU);
  return function(x,y,px,stage){
    x-=63700*size/84;y+=692500*size/84;
    voroB(x,y,size,0.9,11,p.rounding);
    if(stage<=2)return layout(x,y,px,size,stage);
    const d=vBS,membrane=line(d-rim/2,rim/2,px),stroma=aa(-d,px);
    oE=0.03+0.8*membrane+0.29*stroma;oH=0.04*stroma;
    gLab=d<0?'Connective tissue':d<rim?'Cytoplasmic rim':'Empty lipid space';
    if(stage===4&&d>rim-px&&d<rim+4+px){
      const angle=angles[hi(vI,vJ,12)>>>24];
      const arc=abs(wrapA(atan2(vDy,vDx)-angle))*vF;
      oH+=1.9*aa((1-hyp((d-rim-1.05)/1.5,arc/6.5))*1.5,px);
      if(oH>0.9)gLab='Adipocyte nucleus'
    }
  }
}

// Use the slide's own pearl contour, keratin sheets, flattened cells
// and surrounding squamous carcinoma (08scc.js), isolated from the nest.
function pearlField(p,equation){
  const radius=p.radius,ratio=mx(0.55,mn(1.6,equation(radius,p.stretch)/radius));
  const pearls=[[0,0,radius]];
  return function(x,y,px,stage){
    const u=x/ratio,d=pearlDepth(u,y,radius);
    if(stage===1){
      oH=1.8*aa(1.6-hyp(u,y),px)+1.1*line(abs(d),0.65,px);
      oE=0.17*aa(-d,px);gLab='Pearl outline'
    }else if(stage===4){
      sccCells(u,y,px,100,null,pearls,'Squamous cell carcinoma',0,p.maturity/100);
      if(d<0)gLab='Keratin pearl';
      else if(d<=16)gLab='Flattened squamous cells'
    }else if(d<0||stage===3&&d<=16){
      sccPearl(u,y,px,radius,d);
      gLab=d<0?'Keratin pearl':'Flattened squamous cells'
    }else gLab='Surrounding field'
  }
}
