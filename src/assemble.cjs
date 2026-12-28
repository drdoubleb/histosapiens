// The builder and the plain-source debugger must see the same catalogue.
// A module's helpers are local to its block. Filename order preserves menu,
// comparison and search ordering, including compounds with later members.
const fs=require('node:fs'),path=require('node:path');
const read=file=>fs.readFileSync(path.join(__dirname,file),'utf8');
const scripts=dir=>fs.readdirSync(path.join(__dirname,dir)).filter(f=>f.endsWith('.js')).sort();
const template='08_pathology.js';
const cases=scripts('pathology').map(file=>'{\n'+read('pathology/'+file)+'\n}').join('\n');
const catalogue=read(template).replace('// __CASE_MODULES__',()=>cases);
const src=scripts('.').filter(f=>f!==template).map(read).join('\n');
// All sources share one scope, where a second function of the same name would silently replace the first.
const defined=new Set();
for(const [,name] of (src+'\n'+read(template)).matchAll(/^function ([\w$]+)/gm)){if(defined.has(name))throw new Error('Two functions are named '+name);defined.add(name)}
module.exports={catalogue,src};
