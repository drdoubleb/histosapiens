// Read-only inventory of the current checkout. Ignore generated previews,
// installed packages and Git history. No network or image decoder needed.
const fs=require('node:fs'),path=require('node:path'),{execFileSync}=require('node:child_process');
const ROOT=path.resolve(__dirname,'..');
const image=/\.(?:png|jpe?g|gif|webp|avif|svg|tiff?)$/i;

function audit(root){
  const paths=execFileSync('git',['ls-files','-z','--cached','--others','--exclude-standard'],
    {cwd:root,encoding:'utf8',maxBuffer:64*1024*1024}).split('\0').filter(Boolean);
  const sizes=new Map(),used=new Set(),missing=[];
  let checkoutBytes=0;
  for(const file of paths){
    const name=path.join(root,file);
    if(!fs.existsSync(name))continue;
    const stat=fs.lstatSync(name);
    if(!stat.isFile())continue;
    sizes.set(file,stat.size);checkoutBytes+=stat.size
  }
  for(const file of sizes.keys()){
    if(!/\.(md|html?|css)$/i.test(file))continue;
    const lines=fs.readFileSync(path.join(root,file),'utf8').split('\n');
    // Inline and reference-style Markdown links, HTML sources and CSS url().
    // Ignore remote URLs and fragments. Count clickable links as well as embeds.
    const link=/(?:\]\(\s*|^\s*\[[^\]]+\]:\s*|\b(?:src|href)\s*=\s*|url\(\s*)(?:<([^>]+)>|"([^"]+)"|'([^']+)'|([^\s)]+))/gi;
    for(const [i,line] of lines.entries())for(const hit of line.matchAll(link)){
      let url=hit.slice(1).find(Boolean)?.split(/[?#]/)[0];
      if(!url||/^(?:[a-z]+:|\/\/)/i.test(url))continue;
      try{url=decodeURIComponent(url)}catch{continue}
      if(!image.test(url))continue;
      const target=path.posix.normalize(url.startsWith('/')?url.slice(1):path.posix.join(path.posix.dirname(file),url));
      if(sizes.has(target))used.add(target);
      else missing.push({file,line:i+1,target})
    }
  }
  const images=[...sizes].filter(([file])=>image.test(file)).map(([file,bytes])=>({file,bytes})).sort((a,b)=>b.bytes-a.bytes);
  const bytes=rows=>rows.reduce((s,r)=>s+r.bytes,0);
  const unlinked=images.filter(row=>!used.has(row.file));
  return {checkoutBytes,images:images.length,imageBytes:bytes(images),pathologyBytes:bytes(images.filter(r=>r.file.startsWith('docs/pathology/'))),
    linked:used.size,unlinkedBytes:bytes(unlinked),unlinked,missing,largest:images.slice(0,5)}
}

if(require.main===module){
  const a=audit(ROOT),mb=n=>(n/1e6).toFixed(2)+' MB';
  if(process.argv.includes('--json'))console.log(JSON.stringify(a,null,2));
  else{
    console.log('Checkout files (excluding ignored files and history)  '+mb(a.checkoutBytes));
    console.log(a.images+' images  '+mb(a.imageBytes)+'  |  docs/pathology  '+mb(a.pathologyBytes));
    console.log('Largest images');
    for(const r of a.largest)console.log('  '+mb(r.bytes)+'  '+r.file);
    console.log(a.linked+' linked, '+a.unlinked.length+' without local links  '+mb(a.unlinkedBytes));
    for(const r of a.unlinked)console.log('  '+mb(r.bytes)+'  '+r.file);
    console.log('External links and generated paths may still use these files. No files changed.');
    for(const m of a.missing)console.log('  '+m.file+':'+m.line+'  '+m.target);
    console.log(a.missing.length+' broken local image links')
  }
  if(a.missing.length)process.exitCode=1
}
module.exports={audit};
