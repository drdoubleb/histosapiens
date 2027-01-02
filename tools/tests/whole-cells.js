// Are cells whole where one tissue ends and another begins? A tissue that is painted
// over the next one up to a line would slice the nuclei that lie across it. Look
// along such borders for nuclei with a sharp, straight end. The outline of a whole
// nucleus is blended over a pixel, a cut is not, and the border runs on past it.
const assert=require('node:assert/strict');
const fresh=()=>{delete require.cache[require.resolve('../debug.js')];return require('../debug.js').API};
const API=fresh();
// The first tile that an engine ever draws can lie on any lesion.
API.setPlane(0);API.setSex(0);API.setPathology('lch');
API.renderTile(105245.6,291488.7,1.1,64,new Uint8ClampedArray(64*64*4));
const FIELDS=[ // case ('' for Normal), plane, sex, what meets there, x and y in µm
  ['',0,0,'white matter and ventricle',-720,78000],['',0,0,'midbrain and aqueduct',33600,99964],
  ['',1,0,'stroma and endometrial gland',-22200,849200],['',2,0,'white matter and lateral ventricle',20620,15500],
  ['',2,0,'thalamus and ventricle',66000,13550],['',0,0,'submucosa and circular muscle',116595,752061],
  ['alzheimers',0,0,'hippocampus and ventricle',33704,101677],['alzheimers',0,0,'white matter and temporal horn',34255,96044],
  ['colon',1,0,'node and metastasis',-50823,666399],['colon',1,0,'node and mucoid edge',-53555,665617],
  ['colon',1,0,'second node',-44983,656957],['colon',1,0,'second node and gland',-44176,655886],
  ['idc',0,0,'axillary node and metastasis',-146995,399375],['idc',0,0,'sinus of the node',-150083,399566],
  ['idc',1,0,'tubules',-97770,407560],['idc-her2',1,0,'nests and fat',-96488,416840],['idc-her2',0,0,'node and metastasis',-150034,396250],
  ['idc-tnbc',1,0,'compressed stroma and fat',-97000,416800],['idc-tnbc',1,0,'septum',-98320,407745],['ilc',1,0,'single files',-97680,407420],
  ['ilc',1,0,'cells between adipocytes',-96898,416965],['ilc',1,0,'rings around a duct',-94577,408845],['ilc',1,0,'acini of LCIS',-97935,399483],
  ['ilc',0,0,'lobular cells in a node',-150034,396250],
  ['idc-tnbc',1,0,'pushing border at a notch',-101940,404489],['idc-tnbc',1,0,'pushing border',-99224,416068],['idc-tnbc',1,0,'sheet and necrosis',-100945,411335],
  ['idc-tnbc',0,0,'sheet and lymphocytes in a node',-147010,399427],['idc',1,0,'thin wall of a tubule',-95575,405870],['idc',1,0,'tubule beside a trapped fat cell',-100427,403912],['ilc',1,0,'three cells close together in fat',-105974,400801],['idc-her2',1,0,'corner of a nest',-94221,405373],
  ['idc-her2',1,0,'dust in comedo necrosis',-98089,398806],['idc',0,0,'deposit and sinus lining',-151797,398905],['ilc',1,0,'ring round a lobule',-100983,415625],
  ['ilc',1,0,'edge of the fat',-99755,414200],['ilc',1,0,'cell between two seams',-93791,407707],['ilc',1,0,'narrow acinus of LCIS',-97968,400139],
  ['eps',1,0,'trophoblast and stroma',-21017,852834],['eps',1,0,'trophoblast and muscle',-14331,854298],
  ['pstt',1,0,'trophoblast and basal stroma',-20617,853497],['ett',1,0,'nodule and gland',-24018,850850],
  ['psn',1,0,'hyaline nodule and stroma',-22876,850503],['psn',1,0,'nodule and gland',-21084,849749],
  ['glotticscc',0,0,'inflamed stroma and muscle',3638,239804],['hpylori',0,0,'follicle and glands',49542,674562],
  ['crohn',0,0,'fibrosis and circular muscle',116595,752061],['crohn',0,0,'ulcer bed and slough',118070,752627],['uc',0,0,'ulcer bed and slough',116987,752356],
  ['hgsc',0,0,'tumor and ovary',47999,845195],['pdac',0,0,'stroma and acini',-17216,694532],
  ['lung',0,0,'lepidic growth and air',-113773,346999],['sbot',0,0,'papilla and cyst fluid',-56555,831951],
  ['uc-bladder',0,1,'papilla and lumen',3984,872709],['uc-urethra',1,1,'in situ growth and lumen',-37618,895822],
  ['uc-urethra',1,1,'inflamed stroma',-41956,897473],['fl',0,0,'follicle and T cells around it',152190,397467],
  ['fl',0,0,'infiltrate and marrow',123790,857930],['lpl',0,0,'infiltrate and marrow',123586,859444],['lpl',0,0,'infiltrate and fat cell',123376,858304],
  ['',0,0,'hair bulb and fat',3330,2910],['',0,0,'sheath of a hair and fat',3165,2790],['',1,0,'pubic hair bulb and fat',-88091,874608],['',0,1,'beard bulb and fat',63768,174000],
  ['',1,0,'galea and fat',-13286,2452],['',1,0,'galea and loose layer',-12718,2956],['',1,0,'loose layer and pericranium',-25658,5496],['',0,0,'galea and loose layer',-49056,13213],
  ['',0,0,'temporalis and its fascia',73059,70613],['',1,0,'frontalis and galea',-79601,50826],
  ['',0,0,'sac of a resting hair',2876,1290],['',0,0,'secondary germ and papilla',2947,1410],['',1,0,'lobes of a sebaceous gland',-100808,124043],['alopecia',0,0,'inflamed bulb and dermis',-5190,1870],
  ['sll',0,0,'infiltrate and fat cells',123687,857855],['sm',0,0,'mast cells and marrow',124872,858292],
  ['',0,0,'layers of a meningeal artery',42038,34950],['',0,0,'cortical vessel and glia',52405,54977],['',0,0,'cortical vessel and glia',52685,68642],
  ['acute-infarct',0,0,'edge of the infarct',50400,57950],['acute-infarct',0,0,'lines of a clot and the torn cap',42620,222420],['acute-infarct',0,0,'embolus and arterial wall',45150,78410],['acute-infarct',0,0,'neutrophils and pia',59016,84133],['acute-infarct',0,0,'neutrophils and pia',55990,74262],
  ['subacute-infarct',0,0,'macrophages and white matter',40480,72000],['subacute-infarct',0,0,'macrophages and molecular layer',63800,76050],
  ['old-infarct',0,0,'scar and cavity',40660,72250],['old-infarct',0,0,'channel and scar in an artery',45600,78540],['global-ischemia',0,0,'Purkinje cells and glia',44200,123390],
  ['bacterial-meningitis',1,0,'pus and pia',-45550,26000],['bacterial-meningitis',1,0,'clot and wall of a vein',-31030,15200],
  ['myeloma',1,0,'plasma cells and the shell of the sacrum',58274,826639],['aml',1,0,'blasts and the shell of the sacrum',58274,826639],
  ['',1,0,'muscle coat and serosa of the ileum',-35925,814935],['',1,0,'fibers and a tendinous intersection',-85400,610690],['',1,0,'tendon of the rectus abdominis and its sheath',-84310,865300],
  ['',1,0,'anterior rectus sheath and fat',-90641,761295],['',1,0,'anterior rectus sheath and muscle',-87494,583700],['',1,0,'posterior rectus sheath and muscle',-83522,596927],
  ['',1,0,'posterior rectus sheath and transversalis fascia',-84496,780888],['',1,0,'transversalis fascia and preperitoneal fat',-84156,809160],['',1,0,'preperitoneal fat beside an epigastric vessel',-85336,798790],
  ['desmoid',1,0,'tumor and trapped fibers',-86247,782768],['desmoid',1,0,'tumor and rectus sheath',-95644,758196],['desmoid',1,0,'fibers that touch',-80057,760905],
  ['desmoid',1,0,'fibers beside a septum',-90728,739318],['desmoid',1,0,'peritoneum and transversalis fascia',-83498,787379],
  ['desmoid-mesentery',1,0,'tumor and islands of smooth muscle',-36340,814460],['desmoid-mesentery',1,0,'vessel beside an island',-35575,813985],['desmoid-mesentery',1,0,'tumor and the outer coat of the ileum',-37858,815950],
  ['desmoid-mesentery',1,0,'tumor and trapped fat cells',-49608,821570],['desmoid-mesentery',1,0,'lymphocytes and fat cells',-65507,787408],
  ['fsgs',0,0,'scar and spared loops',-100403,752085],['iga-nephropathy',0,0,'crowded stalk and capillaries',-100420,752090],['diabetic-nephropathy',0,0,'edge of a nodule',-100440,752120],
  ['pign',0,0,'cells in closed loops',-100420,752105],['lupus',0,0,'wire loops and stalks',-100405,752121],
  ['ain',0,0,'infiltrate and tubules',-103077,753845],['ain',0,0,'infiltrate beside a corpuscle',-103068,753716],
  ['',0,0,'arcuate artery and tubules',-99401,734370],['',0,0,'arcuate artery and tubules',-99549,734252],['',0,0,'cortical radial artery and tubules',-98402,715989],
  ['',0,0,'perforating arteriole and neurons',34593,73153],['',0,0,'perforating arteriole and a fiber bundle',28050,84540],
  ['nephrosclerosis',0,0,'small tubules in a scar',-107930,757560],['nephrosclerosis',0,0,'small tubules in a scar',-108060,757640],['nephrosclerosis',0,0,'solid glomerulus and collagen',-107865,757640],
  ['nephrosclerosis',0,0,'capsule over a scar',-109330,757700],['nephrosclerosis',0,0,'capsule over a scar',-109310,757900],['nephrosclerosis',0,0,'wrinkled glomerulus and collagen',-109372,762860],
  ['malignant-hypertension',0,0,'onion-skin artery',-101785,752402],['malignant-hypertension',0,0,'onion-skin artery and tubules',-106120,759350],
  ['malignant-hypertension',0,0,'swollen intima of an arcuate artery',-99560,734340],['malignant-hypertension',0,0,'swollen intima and tubules',-102215,754060],
  ['malignant-hypertension',0,0,'necrotic artery',-102271,752750],['malignant-hypertension',0,0,'arterioles between tubules',-100957,751728],
  ['malignant-hypertension',0,0,'blood in tubules and between them',-108080,755880],['malignant-hypertension',0,0,'thrombi and loops',-100400,752200],
  ['crescentic',0,0,'red cell casts and tubules',-100520,752350],['crescentic',0,0,'crescent and capsule',-100400,752235],['crescentic',0,0,'infiltrate and tubules',-103000,753800],
  ['',0,0,'portal venule and hepatocytes',-91640,587500],['hcc',0,0,'capsule and thick plates',-85998,582552],['hcc',0,0,'tumor in a vein',-100700,585500],
  ['hca',0,0,'adenoma and normal plates',-85820,582580],['hca',0,0,'unpaired artery',-91735,581416],['fnh',0,0,'thick artery and scar',-93276,578620],['fnh',0,0,'ductules in a septum',-91404,581765],
  ['iha',0,0,'inflammatory adenoma and normal plates',-85820,582580],['iha',0,0,'artery and its cuff',-91430,582130],['iha',0,0,'plates',-91300,582060],['iha',0,0,'wide sinusoids',-92250,583400],
  ['bhca',0,0,'adenoma and normal plates',-85820,582580],['bhca',0,0,'pseudoglands',-91165,582581],['bhca',0,0,'bile plugs',-93830,577095],['bhca',0,0,'unpaired artery',-96931,574550],
  ['icca',0,0,'glands and collagen',-91052,582116],['icca',0,0,'trapped hepatocytes',-85818,582592],['ecca',0,0,'gland and collagen',-34048,638601],['ecca',0,0,'gland in the sheath of a nerve',-36270,641440],
  ['ecca',0,0,'lining of the stricture',-33300,640749],['ecca',0,0,'front in the fat',-37900,640400],['ecca',0,0,'upper end',-31250,634530],
  ['hcc',0,0,'pseudoglands',-94500,579950],['pbc',0,0,'florid duct',-91709,587594],['psc',0,0,'rings around a duct',-91709,587590],['psc',0,0,'ductules and hepatocytes',-91605,587470],
  ['cirrhosis',0,0,'plates of a nodule',-91400,587600],['acetaminophen',0,0,'edge of the necrosis',-91600,587930],
  ['astro2',0,0,'microcysts',-36004,43302],['astro3',0,0,'gemistocytes and lymphocytes beside a capillary',-32980,41210],
  ['pxa',0,0,'tumor and cortex',-60700,83600],['pilocytic',0,0,'microcysts',-41120,123930],['pilocytic',0,0,'scar round the cyst',-43380,129000],
  ['hemangioblastoma',0,0,'nodule and wall of the cyst',-43950,124000],['sega',0,0,'tumor and caudate nucleus',14500,64500],
  ['hypertensive-brain',0,0,'wall of a lacune',29950,78620],['hypertensive-heart',0,0,'wide fibers',75676,499874]];
const N=170,p=0.4,tile=new Uint8ClampedArray(N*N*4);
function cutNuclei(X,Y){
  API.renderTile(X-N*p/2,Y-N*p/2,p,N,tile);
  const tissue=k=>{const q=API.identify(X+(k%N+0.5-N/2)*p,Y+(Math.floor(k/N)+0.5-N/2)*p,p);return q.organ+'/'+(/^(?:Oligodendrocyte|Astrocyte|Microglial cell)$/.test(q.part)?'White matter':q.part)},   // (a glial cell is not another tissue)
    red=k=>tile[4*k],edge=new Uint8Array(N*N),done=new Uint8Array(N*N);
  for(let j=3;j<N-3;j++)for(let i=3;i<N-3;i++){
    const k=j*N+i;if(red(k)>=128)continue;
    for(const o of [1,-1,N,-N]){
      const full=red(k+2*o)-red(k-o);
      if(red(k+o)>red(k)+42&&red(k+2*o)>140&&full>40&&(red(k+o)-red(k))/full>0.8&&tissue(k)!==tissue(k+o)){edge[k]=1;break}
    }
  }
  const cuts=[];
  for(let k0=0;k0<N*N;k0++){
    if(!edge[k0]||done[k0])continue;
    const run=[k0];done[k0]=1;
    for(const k of run)for(let v=-2;v<=2;v++)for(let u=-2;u<=2;u++){const q=k+v*N+u;if(edge[q]&&!done[q]){done[q]=1;run.push(q)}}
    let ends=[k0,k0],length=0;
    for(const k of run)for(const m of run){const d=Math.hypot(k%N-m%N,Math.floor(k/N)-Math.floor(m/N));if(d>length){length=d;ends=[k,m]}}
    if(run.length<4||length*p<2.4||length*p>14)continue;
    // Two tissues, both without a nucleus, next to either end.
    if(!ends.every(k=>{
      const seen={};
      for(let v=-5;v<=5;v++)for(let u=-5;u<=5;u++){const q=k+v*N+u;if(q>=0&&q<N*N&&red(q)>150){const t=tissue(q);seen[t]=(seen[t]||0)+1}}
      return Object.values(seen).filter(n=>n>3).length>1
    }))continue;
    cuts.push([X+(ends[0]%N-N/2)*p,Y+(Math.floor(ends[0]/N)-N/2)*p].map(Math.round).join(','))
  }
  return cuts
}
let nuclei=0;
for(const [id,plane,sex,site,X,Y] of FIELDS){
  API.setPlane(plane);API.setSex(sex);API.setPathology(id);
  const cuts=cutNuclei(X,Y),what=(id||'Normal')+', '+site;
  let dark=0;for(let k=0;k<N*N;k++)if(tile[4*k]<118)dark++;
  assert(dark>250,what+': the field shows nuclei');
  assert.equal(cuts.length,0,what+': nuclei cut at '+cuts.join('  '));
  nuclei+=dark
}
// Inside a lining both sides of a cut have the same name. Drawn finer, the step itself
// tells them apart: across a cut it lies between one point and the next, and it runs
// straight for more than 1.5 µm.
const LININGS=[
  ['',0,0,'esophagus',34676,561565],['',0,0,'laryngeal gland',9221,229636],['',0,0,'gland in the vocal fold',6029,237543],['',0,0,'Brunner gland',-50668,703657],
  ['',0,0,'foot of a villus in the duodenum',24272,664873],['',0,0,'foot of a villus in the ileum',-90697,810477],['',0,0,'loop of jejunum leaving the plane',41500,724500],
  ['',0,0,'mouth of a crypt, ascending colon',-133511,749354],['',0,0,'mouth of a crypt, descending colon',135054,697999],['',0,0,'parathyroid capillaries',-13221,262465],
  ['',0,0,'thalamic fibers',-12614,65175],['',1,0,'mouth of a crypt, transverse colon',-55347,673770],['',1,0,'basal row of the tongue',-62228,160610],
  ['',1,0,'fungiform papilla',-60930,160440],['',1,0,'mouth of an endometrial gland',-21720,852960],['',1,0,'surface of the endometrium',-23551,851782],
  ['',1,0,'cross-cut bundles of the myometrium',-14821,844714],
  ['eps',1,0,'mouth of a gland',-28125,849577],['ett',1,0,'mouth of a gland',-22262,853366],['psn',1,0,'mouth of a gland',-24009,851389],['pstt',1,0,'mouth of a gland',-27974,849590],
  ['parathyroid-hyperplasia',0,0,'capillaries',-13212,262455],['cowden',0,0,'side of a polyp',-116962,756566],['tonguescc',1,0,'front of the tumor',-60222,162444],
  ['duodenal-adenoma',0,0,'lip of a tubule',-49043,707020],['psoriasis',0,0,'bone edge at an inflamed joint',328376,958441],['tb',0,0,'cuff of a granuloma',-94105,330200],
  ['seminoma',0,1,'septum',11420,957480],['sega',0,0,'ependyma over the tumor',8580,55210],['sega',0,0,'ependyma over the tumor',3360,58240],
  ['astro2',0,0,'lymphocytes beside a vessel',-31745,43075],['astro3',0,0,'lymphocytes and gemistocytes',-32980,41210],['astro2',0,0,'bend of a capillary',-39100,46650],['pxa',0,0,'lymphocytes round a vessel',-60956,87178],
  ['',0,0,'muscle coats back to back inside the duodenojejunal flexure',31601,720641],['',0,0,'muscle coats back to back inside the duodenojejunal flexure',31574,720934],
  ['',0,0,'outer coats back to back inside the duodenojejunal flexure',31531,721394],
  ['ati',0,0,'low lining and a cast',-105786,753953],['ati',0,0,'cells around a cast',-104519,757980],['ati',0,0,'vacuolated cells',-105840,757928],
  ['ain',0,0,'lymphocytes in the lining',-103077,753845],['ain',0,0,'tubules in the infiltrate',-103090,753940]];
const F=300,f=0.15,fine=new Uint8ClampedArray(F*F*4);
function straightCuts(X,Y){
  API.renderTile(X-F*f/2,Y-F*f/2,f,F,fine);
  const red=k=>fine[4*k],edge=new Uint8Array(F*F),done=new Uint8Array(F*F),cuts=[];
  for(let j=3;j<F-3;j++)for(let i=3;i<F-3;i++){
    const k=j*F+i,r=red(k);if(r>=135)continue;
    for(const o of [1,-1,F,-F]){const step=red(k+o)-r,full=red(k+2*o)-red(k-o);if(step>48&&red(k+o)>158&&full>40&&step/full>0.86){edge[k]=1;break}}
  }
  for(let k0=0;k0<F*F;k0++){
    if(!edge[k0]||done[k0])continue;
    const run=[k0];done[k0]=1;
    for(const k of run)for(let v=-1;v<=1;v++)for(let u=-1;u<=1;u++){const q=k+v*F+u;if(edge[q]&&!done[q]){done[q]=1;run.push(q)}}
    if(run.length<9)continue;
    // The line of best fit through the run, and how far the points stray from it.
    let x=0,y=0,a=0,b=0,c=0,low=1e9,high=-1e9,stray=0;
    for(const k of run){x+=k%F/run.length;y+=Math.floor(k/F)/run.length}
    for(const k of run){const u=k%F-x,v=Math.floor(k/F)-y;a+=u*u;b+=v*v;c+=u*v}
    const t=0.5*Math.atan2(2*c,a-b),cs=Math.cos(t),sn=Math.sin(t);
    for(const k of run){const u=k%F-x,v=Math.floor(k/F)-y,l=u*cs+v*sn;low=Math.min(low,l);high=Math.max(high,l);stray+=(v*cs-u*sn)**2/run.length}
    if((high-low+1)*f>1.5&&stray<0.5625&&run.length>0.6*(high-low))cuts.push([X+(x-F/2)*f,Y+(y-F/2)*f].map(Math.round).join(','))
  }
  return cuts
}
for(const [id,plane,sex,site,X,Y] of LININGS){
  API.setPlane(plane);API.setSex(sex);API.setPathology(id);
  const cuts=straightCuts(X,Y),what=(id||'Normal')+', '+site;
  let dark=0;for(let k=0;k<F*F;k++)if(fine[4*k]<118)dark++;
  assert(dark>400,what+': the field shows nuclei');
  assert.equal(cuts.length,0,what+': nuclei cut at '+cuts.join('  '))
}
// Where one tissue turns into another, or an infiltrate thins out, nuclei used to fade
// along a line. Measure how much hematoxylin small nuclei hold beyond their background.
const FADING=[
  ['',1,0,'endometrial and cervical stroma at the internal os',-11000,862300],['',1,0,'cervical stroma',-11813,883184],['',0,0,'cortex and white matter',47810,96918],
  ['crohn',0,0,'rim of a lymphoid aggregate',117139,750635],['uip',0,0,'lymphocytes in a scar',-135691,509028],['chl',0,0,'collagen band',63345,287577],
  ['gbm',0,0,'callosal margin',-2973,57468],['oligo',0,0,'edge in the white matter',-24200,46200],['astro3',0,0,'infiltrated cortex',-34460,48620],['pilocytic',0,0,'scar round the cyst',-43380,129000],
  ['ependymoma',2,0,'gliotic margin',55776,50205],['hemangioblastoma',0,0,'margin in the cerebellum',-43551,128964],
  ['meningioma',0,0,'attachment',22345,11549],['ra',0,0,'fibrin on the synovium',65820,1249800],['tonguescc',1,0,'reaction beside the tumor',-58350,161020],
  ['',1,0,'marrow and the shell of the skull',-77479,52447,0],['',1,0,'marrow and the shell of the sacrum',38868,817389,0]];   // (the last number: how many may be pale)
const W=256,w=0.5,wide=new Uint8ClampedArray(W*W*4),stain=new Float32Array(W*W);
function paleNuclei(X,Y){
  API.renderTile(X-W*w/2,Y-W*w/2,w,W,wide);
  for(let k=0;k<W*W;k++)stain[k]=(-0.85*Math.log(Math.max(1,wide[4*k])/250)+0.045*Math.log(Math.max(1,wide[4*k+1])/248))/0.521;
  const ground=Array.from(stain).sort((a,b)=>a-b)[W*W>>1],seen=new Uint8Array(W*W);let pale=0,dark=0;
  for(let k0=0;k0<W*W;k0++){
    if(seen[k0]||stain[k0]<ground+0.2)continue;
    const run=[k0];seen[k0]=1;let sum=0,inner=0,whole=true;
    for(const k of run){
      const i=k%W,j=Math.floor(k/W);if(i<1||j<1||i>W-2||j>W-2){whole=false;continue}
      let inside=true;for(const q of [k+1,k-1,k+W,k-W])if(stain[q]<ground+0.2)inside=false;else if(!seen[q]){seen[q]=1;run.push(q)}
      if(inside){sum+=stain[k];inner++}
    }
    const area=run.length*w*w;
    if(whole&&area>9&&area<70&&inner>7)if(sum/inner-ground<0.62)pale++;else dark++
  }
  return [pale,dark]
}
for(const [id,plane,sex,site,X,Y,most=2] of FADING){
  API.setPlane(plane);API.setSex(sex);API.setPathology(id);
  const [pale,dark]=paleNuclei(X,Y),what=(id||'Normal')+', '+site;
  assert(dark>8,what+': the field shows nuclei ('+dark+')');
  assert(pale<=most,what+': '+pale+' half faded nuclei beside '+dark+' whole ones')
}
// Megakaryocytes are large enough for a cut to show from far off. Look through the marrow
// beside the shell of some bones and at the front of a tumor. Each one is seen all round.
const {API:M0,ev}=require('../debug.js');
let megas=0;
for(const [id,plane,sex,site,X,Y] of [['',1,0,'L1',29583,594589],['',1,0,'S2',58274,826639],['',1,0,'skull',-19836,8961],['',1,0,'lamina of L4',50097,710011],
  ['',1,0,'T8 spinous process',76817,462334],['',0,0,'skull',41761,10728],['',0,0,'humerus',234899,590128],['',0,0,'femur',-67787,1234736],['lch',0,0,'skull',29475,9699],
  ['pca',0,1,'front in the rib',142951,514434],['pca',0,1,'second front in the rib',142229,515750],['ftc',0,0,'front in the ilium',-120800,855300]]){
  M0.setPlane(plane);M0.setSex(sex);M0.setPathology(id);
  const is=(x,y)=>M0.identify(x,y,1).part==='Megakaryocyte',a=Math.floor(X/200),b=Math.floor(Y/200);
  for(let j=b-7;j<=b+7;j++)for(let i=a-7;i<=a+7;i++){
    const h=ev('hi('+i+','+j+',38)'),x=(i+0.5+((h&65535)/65536-0.5)*0.9)*200,y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*200;
    if(!is(x,y))continue;
    let seen=0;for(let k=0;k<12;k++)if(is(x+17.6*Math.cos(k*Math.PI/6),y+17.6*Math.sin(k*Math.PI/6)))seen++;
    megas++;assert.equal(seen,12,(id||'Normal')+', '+site+': the megakaryocyte at '+Math.round(x)+','+Math.round(y)+' is cut')
  }
}
assert(megas>200,'megakaryocytes looked at: '+megas);
// Lymphocytes of the node that stand just inside the front of a colonic deposit, in
// stroma that has the same name on both sides. A whole one fills the circle around it.
const M=44,near=new Uint8ClampedArray(M*M*4);
function roundness(X,Y){
  API.renderTile(X-M*p/2,Y-M*p/2,p,M,near);
  let start=-1,best=1e9;
  for(let k=0;k<M*M;k++){const d=Math.hypot(k%M-M/2,Math.floor(k/M)-M/2);if(near[4*k]<128&&d<best){best=d;start=k}}
  if(best>6)return 0;
  const run=[start],seen=new Set(run);let x=0,y=0,r=0;
  for(const k of run){x+=k%M;y+=Math.floor(k/M);for(const q of [k+1,k-1,k+M,k-M])if(near[4*q]<128&&!seen.has(q)){seen.add(q);run.push(q)}}
  for(const k of run)r=Math.max(r,Math.hypot(k%M-x/run.length,Math.floor(k/M)-y/run.length)+0.5);
  return run.length*p*p<9?0:run.length/(Math.PI*r*r)
}
API.setPlane(1);API.setSex(0);API.setPathology('colon');
for(const [X,Y] of [[-44176,655885.5],[-44298,657451],[-44455,657470],[-44896,657210],[-45469,656026],[-50651,665767],
  [-50655,665351],[-50848,664795],[-50915,666246],[-52981,666103],[-54009,664774]]){
  const q=roundness(X,Y);assert(q>0.69,'colon: the lymphocyte at '+X+','+Y+' is not whole ('+q.toFixed(2)+')')
}
// Whether a cell stands is found out by the first tile that shows it. The answer
// must not depend on which tile that is, or at which magnification.
const places=[['eps',1,0,-23977,851486],['eps',1,0,-21017,852834],['psn',1,0,-22876,850503],['colon',1,0,-50823,666399],
  ['choriocarcinoma',1,0,-21485,851046],['uc-urethra',1,1,-37777,896122],
  // Capillaries in tissue that a mass has pushed together, then osteoclasts and neutrophils beside a cell that is looked up for the first time
  ['parathyroid-hyperplasia',0,0,16100,262620],['pitnet',1,0,-17275,112025],['lch',0,0,15400,5760],['naegleria',1,0,-52925,128617],
  // Lymphoma cells that take their shape from their neighbors, and the sinusoids they close
  ['fl',0,0,152190,397467],['fl',0,0,123790,857930],['lpl',0,0,123586,859444],
  // Tumor cells that make room for each other, for vessels and for what is left of the muscle and the fat
  ['desmoid',1,0,-86215,782800],['desmoid-mesentery',1,0,-36340,814460],['desmoid-mesentery',1,0,-43270,801176],['desmoid-mesentery',1,0,-49400,822200]];
for(const [id,plane,sex,X,Y] of places){
  const tiles=[];
  for(const px of [0.5,1,1.5,3])for(const [u,v] of [[0,0],[-17,9],[13,-21]])tiles.push([X+u-24*px,Y+v-24*px,px]);
  const draw=order=>{
    const E=fresh(),out=[];E.setPlane(plane);E.setSex(sex);E.setPathology(id);
    for(const k of order){const t=new Uint8ClampedArray(48*48*4);E.renderTile(...tiles[k],48,t);out[k]=Buffer.from(t).toString('latin1')}
    return out
  };
  const up=draw([...tiles.keys()]),down=draw([...tiles.keys()].reverse());
  tiles.forEach((t,k)=>assert(up[k]===down[k],id+': the tile at '+t.map(v=>+v.toFixed(1)).join(',')+' depends on what was drawn before it'))
}
console.log('Borders: no nucleus is cut in '+(FIELDS.length+LININGS.length)+' fields or fades out in '+FADING.length+', and '+megas+' megakaryocytes are whole, whichever tile is drawn first.');
