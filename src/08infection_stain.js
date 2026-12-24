// Brown–Hopps tissue Gram. The cocci retain deep violet over a buff
// background with red nuclei, including those of the neutrophils.
function gramColor(){
  const h=oH,e=oE,m=oMarker;
  cR=mix(250*exp(-0.14*h-0.045*e-0.042*oR-oK-0.1*oY),34,m);
  cG=mix(247*exp(-0.67*h-0.12*e-0.21*oR-oK-0.3*oY),20,m);
  cB=mix(241*exp(-0.35*h-0.355*e-0.36*oR-oK-0.7*oY),90,m)
}
// Silver stains for organisms. Only the modeled organisms take up
// the special reaction (oMarker).
function warthinColor(){
  const h=oH,e=oE+0.45*oR,m=oMarker;
  cR=mix(249*exp(-0.30*h-0.105*e-oK-0.1*oY),38,m);
  cG=mix(243*exp(-0.50*h-0.27*e-oK-0.3*oY),27,m);
  cB=mix(226*exp(-0.86*h-0.74*e-oK-0.7*oY),21,m)
}
// Grocott's methenamine silver with a light green counterstain.
function gmsColor(){
  const h=oH,e=oE+0.6*oR,m=oMarker;
  cR=mix(245*exp(-0.56*h-0.60*e-oK-0.1*oY),31,m);
  cG=mix(248*exp(-0.29*h-0.175*e-oK-0.3*oY),35,m);
  cB=mix(245*exp(-0.43*h-0.42*e-oK-0.7*oY),34,m)
}
