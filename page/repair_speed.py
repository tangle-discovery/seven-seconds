"""repair_speed.py PAGE NEW_PAGE: the one change made to page/index.html after it was published (27 December 2026).

What was wrong: while the page unpacked its shapes, it took its own busy seconds for a slow graphics chip, switched to its
tile-by-tile mode for slow computers and never left it. On an Apple M1 Max it then finished 2 pictures a second at 1152 x 720.
What changed: only the function that chooses the quality. Busy seconds no longer count, up to two pictures are under way at
once, quality goes down one step at a time, and the slow mode is left again when the tiles come quickly.
Measured on the same busy M1 Max, window 1440 x 900 at double density: 48 to 60 finished pictures a second at 1411 x 882 to
2016 x 1260, first own picture after about 4 seconds instead of 8. No shape, number or word of the page changed.
page/live holds a later state of the sources than this page and does not have this change yet.
"""
import re,sys
src=sys.argv[1]; out=sys.argv[2]; t=open(src).read()
a=t.index('function co(e,r,l,_){let y=e.gl'); b=t.index('var Ro=e=>new RegExp',a); old=t[a:b]
new='''function co(e,r,l,_){
/* The governor. It asks one question: does the graphics chip keep pace with the screen? Up to two pictures are under way at once, so waiting for an answer costs no pictures.
   Time in which the page itself was busy (unpacking shapes, a loaded computer) says nothing about the chip and does not count.
   The tile-by-tile mode for slow computers is left again as soon as the tiles come quickly; each failed try waits longer for the next. */
let y=e.gl,a=Math.min(devicePixelRatio||1,_?2:1.75),Z=y.getExtension("WEBGL_debug_renderer_info"),soft=/swiftshader|llvmpipe|software|basic render/i.test(Z?y.getParameter(Z.UNMASKED_RENDERER_WEBGL):""),u=l??(soft?4:_?3:2),q=[],done=0,G=0,O=0,c=0,w=0,W=0,M=0,prev=0,tick=16.7,stalls=0,tn=0,ts=0,tries=0,again=0,high=0,falls=0;
const T={ms:0,frames:0,settled:!1,slow:!1,nx:6,ny:4,level:()=>u},D=h=>Math.max(.6,a*h),
R=h=>{u=Math.min(Rt.length-1,Math.max(0,h));T.slow=!1;Object.assign(e.Q,Rt[u]);_&&(e.Q.tol*=1.3);r(D(Rt[u].px));G=c=w=O=high=0},
f=()=>{T.slow=!0;T.settled=!0;tn=ts=0;again=performance.now()+(tries?4e3*2**tries:0);Object.assign(e.Q,ro);r(Math.min(a,.8))},
down=h=>{W=u+1;M=h+3e3*2**Math.min(4,++falls);u===Rt.length-1?f():R(u+1);T.settled=!0};
T.set=R;T.crawl=f;T.quick=h=>Object.assign(e.Q,h?Eo:ro);T.fit=()=>T.slow?f():R(u);
/* s: how long the chip worked on this one picture */
const judge=(now,s,busy)=>{T.ms=s;G++;T.frames++;
 if(T.slow){T.tile=s;if(!busy){tn++;ts+=s}if(tn>=12){const m=ts/tn;tn=ts=0;if(m<tick*1.5&&tries<4&&now>again){tries++;R(3)}}return}
 if(l!==void 0){T.settled=!0;return}
 if(busy&&stalls<20){stalls++;return}
 if(G<2)return;
 /* finer shapes are on their way to the chip: only a real jam counts */
 if(T.load){if(s>400&&++w>=4)down(now);return}
 if(s>260){if(++w>=3)down(now);return}
 O=O?O*.8+s*.2:s;
 if(O>40){if(++w>5)return down(now)}else w=0;
 /* the two finest levels must keep pace with the screen, or the one below looks better */
 if(u<2&&O>tick*1.6){if(++high>24)return down(now)}else high=0;
 O<tick*1.25?c++:c=0;
 const k=now<M?W:0;if(u>Math.max(k,_?1:0)&&c>=(u>2?6:u>1?30:90))R(u-1);else if(G>4)T.settled=!0};
T.ready=h=>{const now=performance.now(),gap=prev?now-prev:0;prev=now;if(gap>4&&gap<34)tick+=(gap-tick)*.05;const busy=gap>90;
 while(q.length&&y.clientWaitSync(q[0].s,0,0)!==y.TIMEOUT_EXPIRED){const p=q.shift();y.deleteSync(p.s);const s=now-Math.max(p.t,done);done=now;judge(now,s,busy)}
 if(l===void 0&&!T.slow&&!busy&&q.length&&now-Math.max(q[0].t,done)>1500){u>2?f():down(now);return!1}
 return q.length<(T.slow?1:2)};
T.sent=()=>{q.push({s:y.fenceSync(y.SYNC_GPU_COMMANDS_COMPLETE,0),t:performance.now()});y.flush()};R(u);return T}'''
t=t[:a]+new+t[b:]
n=t.count('q=>{F=q})'); assert n==1,n; t=t.replace('q=>{F=q})','q=>{F=q;c.load=q<1})'); open(out,'w').write(t); print('replaced',len(old),'by',len(new),'letters; file',len(t))
