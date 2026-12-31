// ----- registers -----
// The drawing functions of the liver leave what they find in module-level registers. A cell or droplet that is looked up for the first time while a
// point is being drawn runs the same functions at another place. Its search is wrapped in regKeep and regBack, so that the point finds its registers
// as it left them, whether or not the cell was known before. (Searches nest.)
const REGS=[];
let regN=0;
function regKeep(){
  const a=REGS[regN]||(REGS[regN]=new Float64Array(161));regN++;
  a[0]=vF;a[1]=vDx;a[2]=vDy;a[3]=vI;a[4]=vJ;a[5]=vB;a[6]=vNx;a[7]=vNy;
  a[8]=vNI;a[9]=vNJ;a[10]=vBS;a[11]=vF2;a[12]=vF3;a[13]=wDx;a[14]=wDy;a[15]=wI;
  a[16]=wJ;a[17]=nM;a[18]=sgX;a[19]=sgY;a[20]=bnX;a[21]=bnY;a[22]=fitR;a[23]=fitX;
  a[24]=fitY;a[25]=boK;a[26]=boG;a[27]=boU;a[28]=boV;a[29]=boR;a[30]=boZ;a[31]=boN;
  a[32]=boM;a[33]=fdG;a[34]=fdR;a[35]=fdU;a[36]=fdV;a[37]=fdI;a[38]=fdJ;a[39]=tpK;
  a[40]=tpG;a[41]=tpU;a[42]=tpV;a[43]=tpR;a[44]=tpH;a[45]=tpQ;a[46]=sgT;a[47]=sgV;
  a[48]=onC;a[49]=drG;a[50]=drM;a[51]=hepK;a[52]=hepD;a[53]=hepB;a[54]=hepM;a[55]=hepX;
  a[56]=hepY;a[57]=hepW;a[58]=hepE;a[59]=hepH;a[60]=hepP;a[61]=hepMesh;a[62]=hepOpen;a[63]=hepNuc;
  a[64]=cirS;a[65]=cirI;a[66]=cirJ;a[67]=cirK;a[68]=cirG;a[69]=cirU;a[70]=cirV;a[71]=cirR;
  a[72]=cirH;a[73]=shI;a[74]=shJ;a[75]=shB;a[76]=shX;a[77]=shY;a[78]=shR;a[79]=shN;
  a[80]=hcK;a[81]=hcS;a[82]=hcI;a[83]=hcJ;a[84]=hcL;a[85]=hcLZ;a[86]=hvG;a[87]=hvQ;
  a[88]=unK;a[89]=unG;a[90]=unU;a[91]=unV;a[92]=unR;a[93]=unH;a[94]=hmNX;a[95]=hmNY;
  a[96]=fnS;a[97]=fnI;a[98]=fnJ;a[99]=fvG;a[100]=fvU;a[101]=fvV;a[102]=fvR;a[103]=fvH;
  a[104]=fvK;a[105]=icE;a[106]=icL;a[107]=ecS;a[108]=ecG;a[109]=ecD;a[110]=ecA;a[111]=ec0;
  a[112]=ecR;a[113]=ecQ;a[114]=ecT;a[115]=egE;a[116]=egW;a[117]=drL;a[118]=hepQ;a[119]=hcLU;a[120]=hcLV;a[121]=hcLR;a[122]=hcLA;a[123]=hcLI;a[124]=hcLJ;a[125]=fnC;a[126]=icI;a[127]=icJ;a[128]=icB;a[129]=ecK;a[130]=lvdC;a[131]=lvdT;a[132]=lvdO;a[133]=lvdI;a[134]=lvdG;a[135]=lvdL;a[136]=lvdH;a[137]=lvdA;a[138]=ihG;a[139]=ihK;a[140]=itX;a[141]=itY;a[142]=fsX;a[143]=fsY;a[144]=lvdX;a[145]=lvdY;a[146]=ihQ;a[147]=psQ;
  a[148]=pltI;a[149]=pltJ;a[150]=pltB;a[151]=pltX;a[152]=pltY;a[153]=pltN;a[154]=pltU;a[155]=pltV;a[156]=pltE;a[157]=pltF;a[158]=pltR;a[159]=pltK;a[160]=pltG;
}
function regBack(){
  const a=REGS[--regN];
  vF=a[0];vDx=a[1];vDy=a[2];vI=a[3];vJ=a[4];vB=a[5];vNx=a[6];vNy=a[7];
  vNI=a[8];vNJ=a[9];vBS=a[10];vF2=a[11];vF3=a[12];wDx=a[13];wDy=a[14];wI=a[15];
  wJ=a[16];nM=a[17];sgX=a[18];sgY=a[19];bnX=a[20];bnY=a[21];fitR=a[22];fitX=a[23];
  fitY=a[24];boK=a[25];boG=a[26];boU=a[27];boV=a[28];boR=a[29];boZ=a[30];boN=a[31];
  boM=a[32];fdG=a[33];fdR=a[34];fdU=a[35];fdV=a[36];fdI=a[37];fdJ=a[38];tpK=a[39];
  tpG=a[40];tpU=a[41];tpV=a[42];tpR=a[43];tpH=a[44];tpQ=a[45];sgT=a[46];sgV=a[47];
  onC=a[48];drG=a[49];drM=a[50];hepK=a[51];hepD=a[52];hepB=a[53];hepM=a[54];hepX=a[55];
  hepY=a[56];hepW=a[57];hepE=a[58];hepH=a[59];hepP=a[60];hepMesh=a[61];hepOpen=a[62];hepNuc=a[63];
  cirS=a[64];cirI=a[65];cirJ=a[66];cirK=a[67];cirG=a[68];cirU=a[69];cirV=a[70];cirR=a[71];
  cirH=a[72];shI=a[73];shJ=a[74];shB=a[75];shX=a[76];shY=a[77];shR=a[78];shN=a[79];
  hcK=a[80];hcS=a[81];hcI=a[82];hcJ=a[83];hcL=a[84];hcLZ=a[85];hvG=a[86];hvQ=a[87];
  unK=a[88];unG=a[89];unU=a[90];unV=a[91];unR=a[92];unH=a[93];hmNX=a[94];hmNY=a[95];
  fnS=a[96];fnI=a[97];fnJ=a[98];fvG=a[99];fvU=a[100];fvV=a[101];fvR=a[102];fvH=a[103];
  fvK=a[104];icE=a[105];icL=a[106];ecS=a[107];ecG=a[108];ecD=a[109];ecA=a[110];ec0=a[111];
  ecR=a[112];ecQ=a[113];ecT=a[114];egE=a[115];egW=a[116];drL=a[117];hepQ=a[118];hcLU=a[119];hcLV=a[120];hcLR=a[121];hcLA=a[122];hcLI=a[123];hcLJ=a[124];fnC=a[125];icI=a[126];icJ=a[127];icB=a[128];ecK=a[129];lvdC=a[130];lvdT=a[131];lvdO=a[132];lvdI=a[133];lvdG=a[134];lvdL=a[135];lvdH=a[136];lvdA=a[137];ihG=a[138];ihK=a[139];itX=a[140];itY=a[141];fsX=a[142];fsY=a[143];lvdX=a[144];lvdY=a[145];ihQ=a[146];psQ=a[147];
  pltI=a[148];pltJ=a[149];pltB=a[150];pltX=a[151];pltY=a[152];pltN=a[153];pltU=a[154];pltV=a[155];pltE=a[156];pltF=a[157];pltR=a[158];pltK=a[159];pltG=a[160];
}
// unitOnce with the same care
function hepOnce(i,j,s,x,y,find){
  const k=(i*59+j*1013+s*331)&1023;
  if(unitS[k]===s&&unitI[k]===i&&unitJ[k]===j)return unitV[k];
  regKeep();const v=unitOnce(i,j,s,x,y,find);regBack();return v
}
