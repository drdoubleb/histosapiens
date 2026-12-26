// Puts together the page on how the slide is drawn. build.js writes it out, and tools/tests/how.js runs its recipes.
const fs=require('fs'),path=require('path');
const read=file=>fs.readFileSync(path.join(__dirname,file),'utf8');
// The page draws with the slide's own primitives, so that its recipes put the same cells in the same places. Take the few that it
// needs as they stand. If one is moved or renamed, the build stops here.
function part(file,from,to){
  const s=read('../'+file),a=s.indexOf(from),b=s.indexOf(to,a);
  if(a<0||b<0)throw Error('src/how needs the part of src/'+file+' from “'+from+'” to “'+to+'”');
  return s.slice(a,b)
}
const kit="function RecipeKit(){'use strict';\n"+[
  read('../01_core.js'),
  part('08_section.js','let secTable','// A second, broader bend'),
  'let fbC=1,fbS=0;',
  part('03_tissues_basic.js','const FBL=','function fibPw('),
  read('kit.js')
].join('\n')+'\n}\n';
const recipes='const kit=RecipeKit();\n'+read('language.js')+'\n'+read('recipes.js');

// strip takes comments out of code (build.js). The analytics tag, the fonts, the colors and the switch to dark mode are those of the viewer.
function page(strip,viewer){
  const head=viewer.slice(viewer.indexOf('<!-- Google tag'),viewer.indexOf('<!-- End of the head shared')),theme=viewer.match(/<button id="theme".*<\/button>/)?.[0];
  const lean=strip(kit),app=recipes+'\n'+read('stage.js')+'\n'+read('app.js');
  if(!['gtag','fonts.googleapis','--stage:','histosapiens-theme'].every(t=>head.includes(t))||!theme)throw Error('viewer.html: src/how needs the shared head, up to “End of the head shared”, and the button with id “theme”');
  new Function(lean+app);                    // it has to parse
  new Function(lean+'return RecipeKit()')(); // and the kit has to find everything it lends out
  return read('page.html').replace('<!--__HEAD__-->\n',()=>head).replace('<!--__THEME__-->',()=>theme).replace('/*__KIT__*/',()=>lean).replace('/*__APP__*/',()=>app)
}
module.exports={kit,recipes,page};
