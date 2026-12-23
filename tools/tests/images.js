// Exercise the audit in a throwaway checkout, including edits since the last commit.
const fs=require('node:fs'),os=require('node:os'),path=require('node:path');
const assert=require('node:assert/strict'),{execFileSync}=require('node:child_process');
const {audit}=require('../images');
const root=fs.mkdtempSync(path.join(os.tmpdir(),'slide-images-'));
const git=(...args)=>execFileSync('git',args,{cwd:root,encoding:'utf8'});
const write=(file,s)=>fs.writeFileSync(path.join(root,file),s);
try{
  git('init','--quiet');
  fs.mkdirSync(path.join(root,'docs/pathology'),{recursive:true});
  write('.gitignore','ignored.png\n');write('ignored.png','test');
  write('docs/unused.webp','123');
  write('docs/pathology/field 1.jpg','12345');
  write('docs/pathology/README.md','![Field](field%201.jpg#detail)\n![Other](https://example.org/remote.png)\n');
  git('add','.');
  write('docs/new.png','12');
  write('README.md','[illustration]: docs/new.png\n');
  write('viewer.html','<img src="docs/new.png"><style>p{background:url(/docs/new.png)}</style>');
  const status=git('status','--porcelain'),report=audit(root);
  assert.equal(report.images,3);assert.equal(report.imageBytes,10);
  assert.equal(report.linked,2);assert.equal(report.pathologyBytes,5);
  assert.deepEqual(report.unlinked,[{file:'docs/unused.webp',bytes:3}]);
  assert.deepEqual(report.missing,[]);
  assert.equal(git('status','--porcelain'),status);
  write('README.md','Hello\n[Broken](docs/gone.webp?cache=1)');
  assert.deepEqual(audit(root).missing,[{file:'README.md',line:2,target:'docs/gone.webp'}]);
  console.log('Image audit passed for tracked, new, ignored, unlinked, remote and missing images.')
}finally{fs.rmSync(root,{recursive:true,force:true})}
