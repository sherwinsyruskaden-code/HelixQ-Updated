"""Offline 3D view of an experimental protein-ligand complex (canvas, no network, no libraries)."""

from __future__ import annotations

import json
from typing import Any

NOTE = (
    "Experimental structure from the Protein Data Bank, with the ligand that was crystallised. "
    "It is not a prediction and does not show where any candidate would bind."
)


def scene_html(structure: dict[str, Any], *, height: int = 460) -> str:
    keep = {k: structure[k] for k in ("ca", "pocket", "ligand", "pdb_id", "ligand_name")}
    payload = json.dumps({"s": keep}, separators=(",", ":")).replace("</", "<\\/")
    return _TEMPLATE.replace("__DATA__", payload).replace("__HEIGHT__", str(int(height)))


_TEMPLATE = r"""<!doctype html><html lang="en"><head><meta charset="utf-8"><style>
*{box-sizing:border-box}html,body{margin:0;background:transparent;
font-family:Inter,"Segoe UI",system-ui,sans-serif;color:#E6EEF3}
#app{position:relative;height:__HEIGHT__px;border-radius:10px;overflow:hidden;background:
radial-gradient(120% 90% at 50% 40%,#16293A 0%,#0B141C 70%);border:1px solid #1E2F3C}
canvas{width:100%;height:100%;display:block;cursor:grab;touch-action:none}
#bar{position:absolute;left:12px;bottom:12px;display:flex;gap:6px;flex-wrap:wrap}
button{font:inherit;font-size:12px;color:#DCE8EE;background:#162533;border:1px solid #2A4153;
border-radius:6px;padding:5px 10px;cursor:pointer}
button[aria-pressed=true]{background:#1F5F5B;border-color:#5CC8C0;color:#fff}
button:focus-visible{outline:2px solid #5CC8C0;outline-offset:2px}
#key{position:absolute;right:14px;top:12px;font-size:11.5px;color:#9DB2BF;text-align:right;
line-height:1.5;pointer-events:none}
</style></head><body><div id="app"><canvas id="cv" role="img"
aria-label="Protein backbone with its crystallised ligand. Drag to rotate, scroll to zoom."></canvas>
<div id="key"><span style="color:#7FA6BD">&#9632;</span> protein backbone<br>
<span style="color:#A9BFCB">&#9632;</span> residues within 5 &Aring; of the ligand<br>
<span style="color:#5CC8C0">&#9632;</span> crystallised ligand</div>
<div id="bar"><button id="spin" aria-pressed="false">Spin</button>
<button id="pk" aria-pressed="true">Pocket residues</button>
<button id="bb" aria-pressed="true">Backbone</button>
<button id="reset">Reset view</button></div></div><script>
const S=__DATA__.s;let spin=false,zoom=1,showPk=true,showBb=true,R=[[1,0,0],[0,1,0],[0,0,1]];
const COL={6:"#A9BFCB",7:"#5B8DEF",8:"#EE6A63",16:"#E6C34F",15:"#E8903F",9:"#6CCB8E",17:"#6CCB8E"};
const cv=document.getElementById("cv"),ctx=cv.getContext("2d");let W=0,H=0,dpr=1;
function fit(){dpr=devicePixelRatio||1;const r=cv.getBoundingClientRect();W=r.width;H=r.height;
cv.width=W*dpr;cv.height=H*dpr;ctx.setTransform(dpr,0,0,dpr,0,0)}
new ResizeObserver(fit).observe(cv);fit();
const reduce=matchMedia("(prefers-reduced-motion: reduce)").matches;
const mul=(a,b)=>a.map((_,i)=>[0,1,2].map(j=>a[i][0]*b[0][j]+a[i][1]*b[1][j]+a[i][2]*b[2][j]));
const rotX=a=>{const c=Math.cos(a),s=Math.sin(a);return[[1,0,0],[0,c,-s],[0,s,c]]};
const rotY=a=>{const c=Math.cos(a),s=Math.sin(a);return[[c,0,s],[0,1,0],[-s,0,c]]};
const ap=(m,p)=>[m[0][0]*p[0]+m[0][1]*p[1]+m[0][2]*p[2],m[1][0]*p[0]+m[1][1]*p[1]+m[1][2]*p[2],
m[2][0]*p[0]+m[2][1]*p[1]+m[2][2]*p[2]];
let down=null;cv.onpointerdown=e=>{down=[e.clientX,e.clientY];cv.setPointerCapture(e.pointerId)};
cv.onpointermove=e=>{if(!down)return;const dx=e.clientX-down[0],dy=e.clientY-down[1];
down=[e.clientX,e.clientY];R=mul(rotX(dy*.01),mul(rotY(dx*.01),R))};cv.onpointerup=()=>down=null;
cv.addEventListener("wheel",e=>{e.preventDefault();zoom=Math.min(5,Math.max(.4,zoom*(e.deltaY<0?1.1:.91)))},
{passive:false});
let ext=1;for(const p of S.ca)ext=Math.max(ext,Math.hypot(p[0],p[1],p[2]));
let last=0;
function draw(t){const dt=t-last;last=t;if(spin)R=mul(rotY(dt*.0006),R);ctx.clearRect(0,0,W,H);
const sc=Math.min(W,H)*.46/ext*zoom,cx=W/2,cy=H/2,Dp=ext*4+60;
const pr=p=>{const q=ap(R,p),f=Dp/(Dp-q[2]);return[cx+q[0]*sc*f,cy-q[1]*sc*f,q[2],f]};
const L=[];
if(showBb){const q=S.ca.map(pr);for(let i=1;i<q.length;i++){
if(Math.hypot(S.ca[i][0]-S.ca[i-1][0],S.ca[i][1]-S.ca[i-1][1],S.ca[i][2]-S.ca[i-1][2])>4.5)continue;
L.push({z:(q[i][2]+q[i-1][2])/2,k:"s",a:q[i-1],b:q[i],c:"#7FA6BD",w:1.7,al:.6})}}
if(showPk){const q=S.pocket.xyz.map(pr);S.pocket.bonds.forEach(([a,b])=>L.push({z:(q[a][2]+q[b][2])/2,
k:"s",a:q[a],b:q[b],c:COL[S.pocket.atoms[a]]||"#A9BFCB",w:1.8,al:.9}))}
const lq=S.ligand.xyz.map(pr);
S.ligand.bonds.forEach(([a,b])=>L.push({z:(lq[a][2]+lq[b][2])/2+1,k:"s",a:lq[a],b:lq[b],c:"#5CC8C0",
w:4.2*lq[a][3],al:1}));
S.ligand.atoms.forEach((z,i)=>L.push({z:lq[i][2]+1,k:"a",q:lq[i],r:(z==6?.9:1.0)*sc*.3*lq[i][3],
c:z==6?"#5CC8C0":(COL[z]||"#C09CE8")}));
L.sort((u,v)=>u.z-v.z);
for(const e of L){const dep=Math.min(1,Math.max(.25,(e.z+ext)/(2*ext)));
if(e.k=="s"){ctx.globalAlpha=e.al*(.45+.55*dep);ctx.strokeStyle=e.c;ctx.lineWidth=e.w;ctx.lineCap="round";
ctx.beginPath();ctx.moveTo(e.a[0],e.a[1]);ctx.lineTo(e.b[0],e.b[1]);ctx.stroke()}
else{ctx.globalAlpha=1;const r=Math.max(2,e.r),g=ctx.createRadialGradient(e.q[0]-r*.3,e.q[1]-r*.3,r*.1,
e.q[0],e.q[1],r);g.addColorStop(0,"#fff");g.addColorStop(.35,e.c);g.addColorStop(1,"#06202a");
ctx.fillStyle=g;ctx.beginPath();ctx.arc(e.q[0],e.q[1],r,0,7);ctx.fill()}}
ctx.globalAlpha=1;requestAnimationFrame(draw)}
const tog=(id,fn)=>{const b=document.getElementById(id);b.onclick=()=>{const v=fn();b.setAttribute("aria-pressed",v)}};
tog("spin",()=>spin=!spin);tog("pk",()=>showPk=!showPk);tog("bb",()=>showBb=!showBb);
document.getElementById("reset").onclick=()=>{R=[[1,0,0],[0,1,0],[0,0,1]];zoom=1};
R=mul(rotX(-.3),rotY(.4));if(!reduce){spin=true;document.getElementById("spin").setAttribute("aria-pressed",true)}
requestAnimationFrame(draw);
</script></body></html>"""
