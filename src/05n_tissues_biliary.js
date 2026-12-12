// ===== the bile ducts and the pancreatic duct =====
// The large ducts are lined by one row of tall columnar cells, pale, with their nuclei at the base, on a thin lamina propria. Their wall is dense
// collagen with bundles of smooth muscle running in it, few in the hepatic ducts and more towards the duodenum, and small lobules of peribiliary
// glands; outside it, loose adventitia. There is no submucosa and no continuous muscle coat. Where the common bile duct and the pancreatic duct pass
// through the wall of the duodenum, the sphincter of Oddi gathers round them.
function mucBile(t,gm,px,x,y,tm){
  if(gm<0){gLab='Lumen';return}
  if(gm<24){gLab='Columnar epithelium';colEpi(t,gm,24,px,5.4,0,11,0.5);if(gm<1.3)oE+=0.22*det(px,0.6,2.5);return}
  gLab='Lamina propria';lamina(x,y,px);
}
// The wall: collagen with smooth muscle in it where the field n runs above a level set by k, the share of the wall that is muscle. Peribiliary glands,
// each acinus drawn whole or not at all, wherever their lobule field is high enough and the acinus's own centre lies inside this layer.
function ductWall(x,y,px,gg,tmp,o,t0,k,gth){
  if(gth<1&&px<40){
    if(px>=12){if(glandF(x,y)>=gth&&gg>60&&gg<tmp-60){gLab='Peribiliary glands';oE+=0.445;oH+=0.165;return}}   // (from far off: a cluster and the dense wall between its acini, measured)
    else if(glandCell(x,y,gth)){const gs=sdf(o.sh,gaX/1000,gaY/1000)*1000-t0;if(gs>45&&gs<tmp-45){glandDraw(x,y,px);gLab='Peribiliary gland';return}}}
  const n=0.7*vnoise(x/150,y/150,781)+0.3*vnoise(x/48,y/48,782),t=0.5+(n-1+k)*5;
  gLab=t>0.5?'Smooth muscle':'Dense connective tissue';
  fibMus(x,y,px,t,0.62);
}
