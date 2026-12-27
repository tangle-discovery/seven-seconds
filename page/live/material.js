// The skin of every part. The marks follow how the part was made: round the lathe axis run the grooves of the tool, flat faces carry the path of the end mill.
export const FIN = { plain: 0, machined: 1, ground: 2, gear: 3, cutmill: 1, stack: 4, weave: 5, twill: 6, braid: 7 };
// one row of six numbers x 4 for each material: base+metal, rough aniso finish pitch, slope edge coat coatRough, edge colour + grain, cut face colour + cut metal, wave waveMm grainMm sub
export function table(T) { const keys = Object.keys(T), A = new Float32Array(keys.length * 24); keys.forEach((k, i) => { const p = T[k], q = p.cut ?? p, cut = q.base, cm = q.metal;
    A.set([...p.base, p.metal, p.rough, p.aniso, FIN[p.finish] ?? 0, p.pitch, p.slope, p.edge, p.coat, p.coat_rough, ...(p.edge_col ?? p.base), p.grain, ...cut, cm, p.wave, p.wave_mm, p.grain_mm, (p.ior ?? 1.5) + Math.round((q.rough ?? .3) * 50) * 10], i * 24); }); return { keys, A }; }

export const NOISE = `
float h11(float p){p=fract(p*.1031);p*=p+33.33;p*=p+p;return fract(p);}
float h13(vec3 p){p=fract(p*.1031);p+=dot(p,p.zyx+31.32);return fract((p.x+p.y)*p.z);}
float n1(float x){float i=floor(x),f=x-i;f=f*f*(3.-2.*f);return mix(h11(i),h11(i+1.),f);}
float n3(vec3 p){vec3 i=floor(p),f=p-i;f=f*f*(3.-2.*f);return mix(mix(mix(h13(i),h13(i+vec3(1,0,0)),f.x),mix(h13(i+vec3(0,1,0)),h13(i+vec3(1,1,0)),f.x),f.y),mix(mix(h13(i+vec3(0,0,1)),h13(i+vec3(1,0,1)),f.x),mix(h13(i+vec3(0,1,1)),h13(i+vec3(1,1,1)),f.x),f.y),f.z);}
float ign(vec2 p){return fract(52.9829189*fract(dot(p,vec2(.06711056,.00583715))));}`;

// the workshop, painted: seen from the machine. d.y is up here.
export const ROOM = `
float box(vec3 d,vec3 c,vec3 u,vec3 v,vec2 h,float soft){ float t=dot(d,c); if(t<=.02) return 0.; vec3 q=d/t; vec2 p=vec2(dot(q-c,u),dot(q-c,v)); vec2 e=smoothstep(h+soft,h-soft,abs(p)); return e.x*e.y; }
vec3 room(vec3 d){
  float up=d.y,a=atan(d.x,-d.z),e=asin(clamp(up,-1.,1.)); // a round the room, e over the eye line
  vec3 c=mix(vec3(.17,.175,.175),vec3(.085,.085,.088),smoothstep(.16,.62,e)); c*=.82+.36*n3(vec3(a*2.3,e*3.,4.)); c*=1.-.5*smoothstep(.03,.0,abs(fract(a*1.7)-.5)-.06)*smoothstep(.35,.45,e);
  float k0=floor(a*3.6+.3),f0=fract(a*3.6+.3),h=h11(k0+17.),gg=h11(k0*3.+5.),in0=smoothstep(.04,.07,f0)*smoothstep(.96,.93,f0); // lockers, drawers, shelves with boxes, one after the other
  vec3 blue=vec3(.022,.060,.150),red=vec3(.260,.016,.012),green=vec3(.020,.095,.045),grey=vec3(.055,.058,.062); vec3 it=h<.26?blue:h<.44?red:h<.56?green:h<.8?grey:vec3(.20,.13,.07); float top=.06+.26*gg; if(h>=.26&&h<.44) it*=.45+.55*smoothstep(.02,.05,abs(fract(e*16.)-.5)); if(h>=.8) it*=.35+.9*h13(vec3(floor(a*17.),floor(e*13.),2.));
  c=mix(c,it,in0*smoothstep(top+.015,top-.015,e)*step(h,.93));
  c=mix(c,vec3(.34,.215,.12)*(.75+.5*n3(vec3(a*30.,e*90.,1.))),smoothstep(-.085,-.075,e)*smoothstep(-.030,-.040,e)*step(.35,h11(floor(a*1.1)+3.)));
  c=mix(c,mix(vec3(.012),it*.45,step(.55,gg)*.8),smoothstep(-.075,-.085,e)); float fl=smoothstep(-.25,-.29,e); c=mix(c,vec3(.150,.148,.142)*(1.05-.75*smoothstep(-.28,-1.2,e))*(.8+.4*n3(vec3(d.xz/max(.1,-up)*1.6,2.))),fl);
  // the big soft lamp, high on the left; a long strip on the right; a window far behind; a low warm lamp
  vec3 k=normalize(vec3(-.52,.72,.62)),ku=normalize(cross(vec3(0,1,0),k)),kv=cross(k,ku); c=mix(c,vec3(9.2,8.9,8.4),box(d,k,ku,kv,vec2(.52,.36),.05)); c*=1.-.8*(box(d,k,ku,kv,vec2(.62,.46),.03)-box(d,k,ku,kv,vec2(.54,.38),.03));
  vec3 r=normalize(vec3(.95,.22,.28)),ru=normalize(cross(vec3(0,1,0),r)),rv=cross(r,ru); c=mix(c,vec3(5.2,5.5,6.0),box(d,r,ru,rv,vec2(.085,.80),.02));
  vec3 w=normalize(vec3(-1.,.20,.16)),wu=normalize(cross(vec3(0,1,0),w)),wv=cross(w,wu); float win=box(d,w,wu,wv,vec2(.30,.34),.015); vec3 q=d/max(.02,dot(d,w)); float bar=smoothstep(.012,.02,abs(dot(q-w,wu)))*smoothstep(.012,.02,abs(dot(q-w,wv)-.05)); c=mix(c,vec3(2.9,3.3,4.0)*(.25+.75*bar),win);
  vec3 g=normalize(vec3(.45,-.02,-.88)),gu=normalize(cross(vec3(0,1,0),g)),gv=cross(g,gu); c=mix(c,vec3(4.2,2.7,1.5),box(d,g,gu,gv,vec2(.10,.16),.03));
  vec3 t=normalize(vec3(.1,.98,-.2)),tu=vec3(1,0,0),tv=cross(t,tu); c=mix(c,vec3(3.3,3.25,3.1),box(d,t,tu,tv,vec2(.75,.10),.03));
  return c; }`;

export const SKIN = `
uniform highp sampler3D uNoise; // soft noise, painted once: four of them side by side
vec4 z3(vec3 p){ return texture(uNoise,p/32.); } float z1(float x){ return texture(uNoise,vec3(x/32.,.37,.61)).r; }
uniform highp sampler2D uMat; uniform samplerCube uEnv; uniform highp sampler2DShadow uShadow; uniform mat4 uSun; uniform vec3 uSunDir,uFwd; uniform vec3 uEye; uniform float uMips,uTexel,uBend,uTime; uniform int uTaps;
vec4 M(int m,int k){return texelFetch(uMat,ivec2(k,m),0);}
uniform vec2 uSwing; // the leg swings, the room stands
vec3 air(vec3 d,float r){ d.xy=vec2(d.x*uSwing.x-d.y*uSwing.y,d.x*uSwing.y+d.y*uSwing.x); d.y=-d.y; return textureLod(uEnv,vec3(d.x,d.y,d.z),r*uMips).rgb; }
float shade(vec3 p,vec3 n){ float nl=dot(n,uSunDir); vec4 q=uSun*vec4(p+n*uTexel*1.6,1.); vec3 s=q.xyz*.5+.5; if(any(lessThan(s,vec3(0)))||any(greaterThan(s,vec3(1)))) return 1.; float a=ign(gl_FragCoord.xy)*6.2832,sum=0.; for(int i=0;i<uTaps;i++){ float r=sqrt((float(i)+.5)/float(uTaps))*uBend,t=a+float(i)*2.39996; sum+=texture(uShadow,vec3(s.xy+vec2(cos(t),sin(t))*r,s.z-.0006)); } return sum/float(uTaps); }
vec3 skin(int m,vec3 P,vec3 N,vec3 L,vec3 Ln,vec4 lathe,mat3 R,float seed,bool face,vec3 planeN,vec4 glow,float edge){
  vec4 a=M(m,0),b=M(m,1),c=M(m,2),e=M(m,3),f=M(m,4),g=M(m,5); float cutr=floor(g.w/10.)/50.; g.w=mod(g.w,10.); vec3 V=normalize(uEye-P); vec3 base=a.rgb; float metal=a.a,rough=b.x,an=b.y,coat=c.z; int fin=int(b.z+.5); float px=length(fwidth(P))*.7; vec3 T=vec3(0); float slope=c.x,pitch=b.w; vec3 dn=vec3(0);
#ifdef LITE
  if(face){ base=f.rgb; metal=f.a; rough=metal>.5?.3:.6; N=planeN; coat=0.; } an=0.;
#else
  if(face){ // the saw has been here: bright, clean, one pass of an end mill over everything
    base=f.rgb; metal=f.a; if(metal>.5){ rough=cutr; an=.5; coat=0.; } else { rough=min(.7,rough+.15); an=.25; coat=0.; } N=planeN; vec3 u=normalize(cross(planeN,abs(planeN.z)>.8?vec3(1,0,0):vec3(0,0,1))),v=cross(planeN,u); float x=dot(P,u),y=dot(P,v); float yy=abs(fract(y/11.)-.5)*11.-1.; float arc=x+sqrt(max(42.-yy*yy,.5)); float fd=smoothstep(.5,.12,px/.30); dn+=u*(z1(arc/.30)-.5)*.16*fd; dn+=u*(z1(arc/1.7)-.5)*.045; T=normalize(v-u*yy/sqrt(max(42.-yy*yy,.5)));
  } else {
    base*=1.+(seed-.5)*.12; float ed=edge*c.y*(.35+.65*smoothstep(.3,.6,z3(L*.6+seed*13.).b))*1.5; if(ed>0.){ ed=min(ed,1.); base=mix(base,e.rgb*1.3,ed); metal=mix(metal,.6,ed); rough=mix(rough,.3,ed*.5); } int ax=int(lathe.w+.5); bool cutm=fin>=1&&fin<=3; vec3 A=ax==1?vec3(1,0,0):ax==2?vec3(0,1,0):vec3(0,0,1); vec3 q=L-lathe.xyz; float z=dot(q,A); vec3 rad=q-A*z; float r=length(rad); vec3 er=rad/max(r,1e-4),et=cross(A,er); float tn=ax>0?smoothstep(.10,.03,abs(dot(Ln,et))):0.;
    if(cutm){ // turned where it was turned, milled elsewhere
      vec3 mer=cross(et,Ln); float s=dot(mer,q); float fd=smoothstep(.55,.12,px/pitch); float k=(z1(s/pitch+seed*71.)-.5)+.5*(z1(s/pitch*.31+seed*31.)-.5); vec3 h=abs(Ln.z)>.85?vec3(1,0,0):normalize(cross(vec3(0,0,1),Ln)); float fl=smoothstep(.85,.95,abs(Ln.z)); vec3 w=cross(Ln,h); float x=dot(L,h),y=dot(L,w); float yy=(abs(fract(y/6.4+seed)-.5)*2.*3.2-.6); float rt=sqrt(max(25.-yy*yy,.5)); float u=fl>.5?x+rt:x; vec3 dir=fl>.5?normalize(h+w*(-yy/rt)):h; float k2=(z1(u/pitch)-.5)+.6*(z1(u/pitch*.27)-.5);
      dn+=R*(mer*k*tn+dir*k2*(1.-tn))*4.*slope*fd; dn+=R*(mer*tn+dir*(1.-tn))*(z1((tn>.5?s:u)/1.9+seed*9.)-.5)*slope*.8; T=R*normalize(mix(fl>.5?cross(Ln,dir):vec3(0,0,1)+vec3(1e-3,0,0),et,tn)); an*=mix(.75,1.,tn); }
    else if(fin==4){ float zz=L.z/.2,side=1.-smoothstep(.85,.95,abs(Ln.z)); base*=mix(1.,.62+.76*h11(floor(zz)+seed*50.),side*.7); T=ax>0?R*et:vec3(0); an=.35; }
    else if(fin==5){ float k=3.14159/pitch; dn+=R*vec3(sin(L.x*k)*sin(L.y*k),cos((L.x+L.y)*k),0.)*slope*smoothstep(.5,.1,px/pitch); }
    else if(fin==6){ float u=(ax>0?atan(q.y,q.x)*r:L.x)/pitch,v=(ax==1?L.x:ax==2?L.y:L.z)/pitch; float ck=step(.4,fract((floor(u)+floor(v))*.25)); base=mix(base,vec3(.045,.045,.048),ck); an=.7; T=R*(ck>.5?A:et); }
    else if(fin==7){ float u=(ax>0?atan(q.y,q.x)*r:L.x+L.y)/pitch,v=dot(L,A)/pitch; float w=sin((u+v)*3.1416)*sin((u-v)*3.1416); base*=.65+.5*w; dn+=N*0.; }
    if(e.a>0.){ float k=1./max(g.z,.02); float fd=smoothstep(.7,.2,px*k); if(fd>.01) dn+=(z3(L*k).rgb-.5)*2.5*e.a*fd; }
    if(g.x>0.){ float k=1./g.y; dn+=(z3(L*k).rgb-.5)*2.2*g.x*smoothstep(1.2,.3,px*k); }
    float patchy=z3(L*.35+seed*40.).r*.6+z3(L*1.3).g*.4; rough=clamp(rough+(patchy-.5)*.09,.045,.95);
  }
#endif
  N=normalize(N+dn); float nv=dot(N,V); if(nv<.02){ N=normalize(N+V*(.03-nv)); nv=max(dot(N,V),.02); }
  vec3 F0=mix(vec3(pow((g.w-1.)/(g.w+1.),2.)),base,metal); vec3 rgh=vec3(rough); 
  float sh=shade(P,face?planeN:N); float nl=max(dot(N,uSunDir),0.);
  // light from the room: a stretched highlight is a fan of normals across the grooves
  vec3 spec=vec3(0); float hot=0.; float ra=rough; if(an>.05&&dot(T,T)>.1){ T=normalize(T-N*dot(T,N)); vec3 B=cross(N,T); float wide=rough*rough*(1.+an*3.2)*1.15; ra=rough*(1.-an*.45); for(int i=-FAN;i<=FAN;i++){ float t=float(i)/float(FAN); vec3 n=normalize(N+B*t*wide*1.35); vec3 r=reflect(-V,n); float w=exp(-t*t*2.); spec+=air(r,ra)*w*mix(1.,sh,smoothstep(.55,.9,dot(r,uSunDir))); hot+=w; } spec/=hot; }
  else { vec3 r=reflect(-V,N); r=normalize(mix(r,N,rough*rough*.6)); spec=air(r,ra)*mix(1.,sh,smoothstep(.55,.9,dot(r,uSunDir))); }
  if(face){ vec3 c0=reflect(-uFwd,planeN),r=reflect(-V,N); vec3 q=r-c0; spec=spec*.5+vec3(.62,.61,.595)*(.80+.42*seed)*exp(-dot(q,q)*5.)*(metal>.5?1.:.35); }
  vec4 c0=vec4(-1,-.0275,-.572,.022),c1=vec4(1,.0425,1.04,-.04),rr=rough*c0+c1; float a4=min(rr.x*rr.x,exp2(-9.28*nv))*rr.x+rr.y; vec2 AB=vec2(-1.04,1.04)*a4+rr.zw; vec3 Fs=F0*AB.x+AB.y;
  vec3 dif=base*(1.-metal)*(air(N,1.)*.62+vec3(1.75,1.70,1.62)*nl*sh+vec3(.34,.35,.36)*max(dot(N,uFwd),0.));
  vec3 col=dif+spec*Fs; if(coat>0.){ vec3 r=reflect(-V,N); float fc=.04+.96*pow(1.-nv,5.); col=mix(col,air(r,c.w)*mix(1.,sh,smoothstep(.6,.9,dot(r,uSunDir))),fc*coat); }
  if(glow.a>0.){ float l=dot(col,vec3(.3,.6,.1)); col=mix(col,glow.rgb*(.35+l*1.4)+glow.rgb*pow(1.-nv,2.)*.6,glow.a); }
  return col; }`;
