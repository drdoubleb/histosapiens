// ---------- sharing a round or a tour ----------
// A sheet with the link and its QR code, for a class to scan from the screen. A
// small copy can stay in the corner for those who come late.
const sharing=(()=>{
  const sheet=$('share'),corner=$('shareCorner');
  let address='',copied=0,fine=false;
  // A picture can be copied into a handout. Black on white is right in dark mode too.
  function picture(rows){
    const n=rows.length+8,px=Math.ceil(900/n),c=document.createElement('canvas'),g=c.getContext('2d');
    c.width=c.height=n*px;
    g.fillStyle='#fff';g.fillRect(0,0,c.width,c.height);g.fillStyle='#000';
    rows.forEach((row,y)=>row.forEach((dark,x)=>{if(dark)g.fillRect((x+4)*px,(y+4)*px,px,px)}));
    return c.toDataURL()
  }
  function clear(){address='';corner.hidden=true;if(sheet.open)sheet.close()}
  function open(title,hash,note){
    const url=shareAddress(location,hash);
    if(url!==address){
      clear();address=url;
      const rows=qrCode(url),src=rows?picture(rows):'';
      for(const img of [$('shareCode'),corner.firstElementChild])img.src=src;
      sheet.classList.toggle('long',!rows);
      // From the back of a room, a phone needs its zoom for more squares than this.
      fine=rows?.length>69
    }
    $('shareTitle').textContent=title;
    $('shareNote').textContent='Scan the code or open the link. '+note+(fine?' A long list has a fine code. Zoom in to scan it from a distance.':'');$('shareCopy').textContent='Copy link';
    corner.hidden=true;sheet.showModal()
  }
  $('shareCopy').onclick=async()=>{
    if(!await copyAddress(address))return;
    $('shareCopy').textContent='Copied';
    clearTimeout(copied);copied=setTimeout(()=>{$('shareCopy').textContent='Copy link'},2000)
  };
  $('shareKeep').onclick=()=>{sheet.close();corner.hidden=false};
  $('shareClose').onclick=()=>sheet.close();
  // A click beside the sheet closes it too.
  sheet.onclick=e=>{
    const r=sheet.getBoundingClientRect();
    if(e.target===sheet&&(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom))sheet.close()
  };
  corner.onclick=()=>{corner.hidden=true;sheet.showModal()};
  // The small copy belongs to one link. match() puts it away when another one opens.
  return {open,clear,match(hash){if(address!==shareAddress(location,hash))clear()}}
})();
