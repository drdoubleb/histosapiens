// ---------- short codes and QR codes ----------
// A shared link names each question by a short code, so that fifty of them still
// fit in a QR code that a phone can read from a screen. Nothing here touches the
// page. tools/tests/codes.js checks it without a browser.

// No 0, 1, I or O. A QR code packs capitals and digits more tightly than other text.
const codeLetters='23456789ABCDEFGHJKLMNPQRSTUVWXYZ';
function textHash(text){
  let h=2166136261;
  for(const c of text)h=Math.imul(h^c.codePointAt(0),16777619);
  h=Math.imul(h^h>>>16,2246822507);h=Math.imul(h^h>>>13,3266489909);
  return (h^h>>>16)>>>0
}
// Five letters made from a permanent ID. Changing this would break every link in use.
function shortCode(id){
  const h=textHash(id);let code='';
  for(let i=0;i<25;i+=5)code+=codeLetters[h>>>i&31];
  return code
}
// Random numbers from 0 up to 1 that are the same on every device for the same text.
function seeded(text){
  let a=textHash(text);
  return ()=>{
    a=a+0x6d2b79f5|0;
    let t=Math.imul(a^a>>>15,a|1);
    t^=t+Math.imul(t^t>>>7,t|61);
    return ((t^t>>>14)>>>0)/4294967296
  }
}

// The QR code for a text, as rows of 0 and 1 without the white border, or null if the
// text is too long. It is the smallest that holds the text. It then takes the stronger
// of two levels of error correction (M rather than L) if that needs no more room.
const qrCode=(()=>{
  const tight='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ $%*+-./:';
  // For versions 1 to 40: correction bytes in each block, then the number of blocks.
  const levels={
    L:[[7,10,15,20,26,18,20,24,30,18,20,24,26,30,22,24,28,30,28,28,28,28,30,30,26,28,30,30,30,30,30,30,30,30,30,30,30,30,30,30],
      [1,1,1,1,1,2,2,2,2,4,4,4,4,4,6,6,6,6,7,8,8,9,9,10,12,12,12,13,14,15,16,17,18,19,19,20,21,22,24,25]],
    M:[[10,16,26,18,24,16,18,22,22,26,30,22,22,24,24,28,28,26,26,26,26,28,28,28,28,28,28,28,28,28,28,28,28,28,28,28,28,28,28,28],
      [1,1,1,2,2,4,4,4,5,5,5,8,9,9,10,10,11,13,14,16,17,17,18,20,21,23,25,26,28,29,31,33,35,37,38,40,43,45,47,49]]
  };
  // Bytes in all blocks of a version, once the fixed patterns have taken their squares.
  function bytesIn(v){
    let bits=(16*v+128)*v+64;
    if(v>1){const n=Math.floor(v/7)+2;bits-=(25*n-10)*n-55;if(v>6)bits-=36}
    return bits>>3
  }
  const room=(v,level)=>bytesIn(v)-levels[level][0][v-1]*levels[level][1][v-1];
  // Whatever follows the last small letter or sign goes in as capitals and digits.
  function toBits(text,v){
    const bits=[],put=(n,k)=>{while(k--)bits.push(n>>k&1)};
    let cut=text.length;
    while(cut&&tight.includes(text[cut-1]))cut--;
    if(text.length-cut<8)cut=text.length;
    const plain=new TextEncoder().encode(text.slice(0,cut)),rest=text.slice(cut);
    put(4,4);put(plain.length,v<10?8:16);
    for(const b of plain)put(b,8);
    if(rest){
      put(2,4);put(rest.length,v<10?9:v<27?11:13);
      for(let i=0;i<rest.length;i+=2)
        if(i+1<rest.length)put(tight.indexOf(rest[i])*45+tight.indexOf(rest[i+1]),11);
        else put(tight.indexOf(rest[i]),6)
    }
    return bits
  }
  // Reed–Solomon correction in the field with 256 elements.
  const power=[],log=[];
  for(let i=0,x=1;i<255;i++){power[i]=x;log[x]=i;x<<=1;if(x>255)x^=285}
  const times=(a,b)=>a&&b?power[(log[a]+log[b])%255]:0;
  function correction(data,n){
    let divisor=[1];
    for(let i=0;i<n;i++){
      const next=Array(divisor.length+1).fill(0);
      divisor.forEach((c,j)=>{next[j]^=c;next[j+1]^=times(c,power[i])});
      divisor=next
    }
    const rest=Array(n).fill(0);
    for(const b of data){
      const first=b^rest.shift();rest.push(0);
      for(let i=0;i<n;i++)rest[i]^=times(divisor[i+1],first)
    }
    return rest
  }
  function allBytes(bits,v,level){
    const capacity=room(v,level),extra=levels[level][0][v-1],count=levels[level][1][v-1];
    for(let i=0;i<4&&bits.length<capacity*8;i++)bits.push(0);
    while(bits.length%8)bits.push(0);
    const data=[];
    for(let i=0;i<bits.length;i+=8)data.push(parseInt(bits.slice(i,i+8).join(''),2));
    for(let pad=236;data.length<capacity;pad^=253)data.push(pad);
    // The last blocks can be one byte longer. Take the blocks in turn, byte by byte.
    const total=bytesIn(v),long=total%count,size=Math.floor(total/count)-extra,blocks=[];
    for(let i=0,at=0;i<count;i++){
      const part=data.slice(at,at+=size+(i<count-long?0:1));
      blocks.push([part,correction(part,extra)])
    }
    const out=[];
    for(let i=0;i<=size;i++)for(const [part] of blocks)if(i<part.length)out.push(part[i]);
    for(let i=0;i<extra;i++)for(const [,more] of blocks)out.push(more[i]);
    return out
  }
  const masks=[(x,y)=>(x+y)%2,(x,y)=>y%2,x=>x%3,(x,y)=>(x+y)%3,(x,y)=>(Math.floor(x/3)+Math.floor(y/2))%2,
    (x,y)=>x*y%2+x*y%3,(x,y)=>(x*y%2+x*y%3)%2,(x,y)=>((x+y)%2+x*y%3)%2];
  function lay(bytes,v,level,mask){
    const n=v*4+17,rows=Array.from({length:n},()=>Array(n).fill(0)),fixed=rows.map(r=>r.map(()=>false));
    const set=(x,y,dark)=>{if(x>=0&&y>=0&&x<n&&y<n){rows[y][x]=Number(dark);fixed[y][x]=true}};
    for(let i=0;i<n;i++){set(6,i,i%2===0);set(i,6,i%2===0)}
    // The square targets in three corners, and the small ones between them.
    const target=(cx,cy,r,light)=>{for(let y=-r;y<=r;y++)for(let x=-r;x<=r;x++)set(cx+x,cy+y,!light.includes(Math.max(Math.abs(x),Math.abs(y))))};
    for(const [x,y] of [[3,3],[n-4,3],[3,n-4]])target(x,y,4,[2,4]);
    if(v>1){
      const k=Math.floor(v/7)+2,step=v===32?26:Math.ceil((v*4+4)/(k*2-2))*2,at=[6];
      for(let p=n-7;at.length<k;p-=step)at.splice(1,0,p);
      at.forEach((y,j)=>at.forEach((x,i)=>{if(!(i===0&&j===0||i===0&&j===k-1||i===k-1&&j===0))target(x,y,2,[1])}))
    }
    // Which level and mask it has, twice, and from version 7 the version.
    const kind=(level==='L'?8:0)+mask;let r=kind;
    for(let i=0;i<10;i++)r=r<<1^(r>>9)*0x537;
    const format=(kind<<10|r)^0x5412,bit=i=>format>>i&1;
    for(let i=0;i<6;i++)set(8,i,bit(i));
    set(8,7,bit(6));set(8,8,bit(7));set(7,8,bit(8));
    for(let i=9;i<15;i++)set(14-i,8,bit(i));
    for(let i=0;i<8;i++)set(n-1-i,8,bit(i));
    for(let i=8;i<15;i++)set(8,n-15+i,bit(i));
    set(8,n-8,1);
    if(v>6){
      let r=v;for(let i=0;i<12;i++)r=r<<1^(r>>11)*0x1f25;
      const all=v<<12|r;
      for(let i=0;i<18;i++){const a=n-11+i%3,b=Math.floor(i/3);set(a,b,all>>i&1);set(b,a,all>>i&1)}
    }
    // The bytes run up and down in pairs of columns from the lower right corner.
    let k=0;
    for(let right=n-1;right>0;right-=2){
      if(right===6)right=5;
      const up=(right+1&2)===0;
      for(let i=0;i<n;i++)for(const x of [right,right-1]){
        const y=up?n-1-i:i;
        if(fixed[y][x])continue;
        rows[y][x]=(k<bytes.length*8?bytes[k>>3]>>7-(k&7)&1:0)^(masks[mask](x,y)===0?1:0);k++
      }
    }
    return rows
  }
  // Long runs, solid blocks, false targets and an uneven mix of dark and light are
  // hard to read. Of the eight masks, take the one with the least of them.
  function flaws(rows){
    const n=rows.length;let sum=0,dark=0;
    for(const line of [...rows,...rows.map((_,x)=>rows.map(r=>r[x]))]){
      const s=line.join('');
      for(const [run] of s.matchAll(/0{5,}|1{5,}/g))sum+=run.length-2;
      for(let i=0;i+11<=n;i++)if(['00001011101','10111010000'].includes(s.slice(i,i+11)))sum+=40
    }
    for(let y=0;y<n;y++)for(let x=0;x<n;x++){
      dark+=rows[y][x];
      if(x&&y&&rows[y][x]===rows[y-1][x]&&rows[y][x]===rows[y][x-1]&&rows[y][x]===rows[y-1][x-1])sum+=3
    }
    return sum+10*Math.floor(Math.abs(dark/n/n-.5)*20)
  }
  return text=>{
    for(let v=1;v<=40;v++){
      const bits=toBits(text,v);
      if(bits.length>room(v,'L')*8)continue;
      const level=bits.length>room(v,'M')*8?'L':'M',bytes=allBytes(bits,v,level);
      const drawn=masks.map((_,mask)=>lay(bytes,v,level,mask)),worst=drawn.map(flaws);
      return drawn[worst.indexOf(Math.min(...worst))]
    }
    return null
  }
})();
