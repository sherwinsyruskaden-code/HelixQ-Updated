"""Interactive 3D molecule viewer: RDKit conformers rendered by a small self-contained canvas script.

No external JavaScript is loaded, so the viewer works offline and adds no dependency. Conformers
come from RDKit's ETKDG embedding followed by an MMFF94 (or UFF) energy minimisation. They are
*computed shapes of the isolated molecule*, not docked or binding poses, and the viewer says so.
The "flex" animation interpolates linearly between aligned conformers as a visual aid only.
"""

from __future__ import annotations

import json
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

NOTE = (
    "Shape computed by RDKit (ETKDG embedding, MMFF94 minimisation) for the molecule on its own. "
    "It is not a docked pose and says nothing about how the compound binds."
)


def build_molecule(smiles: str, n_confs: int = 5, seed: int = 7) -> dict[str, Any] | None:
    """Heavy-atom coordinates for up to ``n_confs`` low-energy conformers, or ``None`` on failure."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumHeavyAtoms() > 90:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.pruneRmsThresh = 0.4
    params.useRandomCoords = True
    cids = list(AllChem.EmbedMultipleConfs(mol, n_confs, params))
    if not cids:
        return None
    energies: list[float] = []
    method = "MMFF94"
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=300)
        energies = [float(e) for _, e in res]
    except (RuntimeError, ValueError):
        method = "UFF"
        res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=300)
        energies = [float(e) for _, e in res]
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if len(cids) > 1:
        rdMolAlign.AlignMolConformers(mol, atomIds=heavy)
    order = np.argsort(energies)
    index = {a: i for i, a in enumerate(heavy)}
    confs = []
    for o in order:
        xyz = mol.GetConformer(cids[int(o)]).GetPositions()[heavy]
        confs.append(xyz)
    centre = confs[0].mean(axis=0)
    confs = [np.round(c - centre, 2).tolist() for c in confs]
    bonds = [
        [index[b.GetBeginAtomIdx()], index[b.GetEndAtomIdx()], round(b.GetBondTypeAsDouble())]
        for b in mol.GetBonds()
        if b.GetBeginAtom().GetAtomicNum() > 1 and b.GetEndAtom().GetAtomicNum() > 1
    ]
    e0 = min(energies)
    return {
        "atoms": [mol.GetAtomWithIdx(a).GetAtomicNum() for a in heavy],
        "bonds": bonds,
        "confs": confs,
        "rel_energy": [round(energies[int(o)] - e0, 2) for o in order],
        "method": method,
    }


def scene_html(items: list[dict[str, Any]], *, height: int = 560, aria: str = "") -> str:
    """Self-contained HTML for a viewer over ``items`` (each: name, detail, badge, + molecule)."""
    payload = json.dumps({"items": items, "note": NOTE}, separators=(",", ":")).replace(
        "</", "<\\/"
    )
    return (
        _TEMPLATE.replace("__DATA__", payload)
        .replace("__HEIGHT__", str(int(height)))
        .replace("__ARIA__", aria or "Interactive 3D molecule viewer")
    )


_TEMPLATE = r"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<style>
*{box-sizing:border-box}html,body{margin:0;height:100%;background:transparent;
font-family:Inter,"Segoe UI",system-ui,sans-serif;color:#E6EEF3}
#app{display:flex;height:__HEIGHT__px;border-radius:10px;overflow:hidden;background:#0B141C;
border:1px solid #1E2F3C}
#stage{position:relative;flex:1;min-width:0;background:radial-gradient(120% 90% at 50% 40%,
#16293A 0%,#0B141C 70%)}
canvas{width:100%;height:100%;display:block;cursor:grab;touch-action:none}
canvas:active{cursor:grabbing}
#hud{position:absolute;left:14px;top:12px;right:14px;pointer-events:none}
#hud h2{margin:0;font-size:17px;font-weight:650;letter-spacing:-.01em}
#hud p{margin:3px 0 0;font-size:12.5px;color:#9DB2BF}
#bar{position:absolute;left:12px;bottom:12px;right:12px;display:flex;gap:6px;flex-wrap:wrap;
align-items:center}
button{font:inherit;font-size:12px;color:#DCE8EE;background:#162533;border:1px solid #2A4153;
border-radius:6px;padding:5px 10px;cursor:pointer}
button:hover{background:#1D3144}button[aria-pressed=true]{background:#1F5F5B;border-color:#5CC8C0;
color:#fff}button:focus-visible{outline:2px solid #5CC8C0;outline-offset:2px}
#foot{position:absolute;right:14px;bottom:50px;font-size:11px;color:#7F95A3;max-width:46%;
text-align:right;line-height:1.35}
#list{width:230px;overflow:auto;border-left:1px solid #1E2F3C;background:#0E1A24;padding:8px}
.card{display:block;width:100%;text-align:left;margin:0 0 6px;padding:8px 10px;border-radius:8px;
background:#122230;border:1px solid #1E3142}
.card[aria-pressed=true]{border-color:#5CC8C0;background:#173A3E}
.card b{display:block;font-size:13px;font-weight:600;color:#EAF2F6;white-space:nowrap;
overflow:hidden;text-overflow:ellipsis}.card span{font-size:11.5px;color:#9DB2BF}
.rank{display:inline-block;min-width:20px;text-align:center;margin-right:6px;border-radius:4px;
background:#2A4153;color:#DCE8EE;font-size:11px;padding:0 4px}
@media(max-width:620px){#app{flex-direction:column}#list{width:auto;max-height:36%;
border-left:0;border-top:1px solid #1E2F3C}}
</style></head><body>
<div id="app"><div id="stage"><canvas id="cv" role="img" aria-label="__ARIA__"></canvas>
<div id="hud"><h2 id="t"></h2><p id="d"></p><p id="cl" style="font-size:11.5px;color:#7F95A3"></p></div>
<div id="bar"><button id="spin" aria-pressed="false">Spin</button>
<button id="flex" aria-pressed="false" title="Morph through the computed conformers">Flex</button>
<button id="sty0" aria-pressed="true">Balls</button>
<button id="sty1" aria-pressed="false">Sticks</button>
<button id="sty2" aria-pressed="false">Fill</button>
<button id="reset">Reset view</button></div></div>
<div id="list" role="list" aria-label="Candidates"></div></div>
<script>
const D=__DATA__;const items=D.items;let cur=0,style=0,spin=false,flex=false,zoom=1,
R=[[1,0,0],[0,1,0],[0,0,1]];
const COL={6:"#A9BFCB",7:"#5B8DEF",8:"#EE6A63",9:"#6CCB8E",16:"#E6C34F",15:"#E8903F",
17:"#6CCB8E",35:"#B5654A",53:"#9A6AC9"};
const VDW={6:1.7,7:1.55,8:1.52,9:1.47,16:1.8,15:1.8,17:1.75,35:1.85,53:1.98};
const colour=z=>COL[z]||"#C09CE8",vdw=z=>VDW[z]||1.8;
function shade(h,f){const n=parseInt(h.slice(1),16);let r=n>>16,g=n>>8&255,b=n&255;
if(f>=0){r+=(255-r)*f;g+=(255-g)*f;b+=(255-b)*f}else{r*=1+f;g*=1+f;b*=1+f}
return`rgb(${r|0},${g|0},${b|0})`}
const cv=document.getElementById("cv"),ctx=cv.getContext("2d");let W=0,H=0,dpr=1;
function fit(){dpr=window.devicePixelRatio||1;const r=cv.getBoundingClientRect();W=r.width;
H=r.height;cv.width=W*dpr;cv.height=H*dpr;ctx.setTransform(dpr,0,0,dpr,0,0)}
new ResizeObserver(fit).observe(cv);fit();
const reduce=matchMedia("(prefers-reduced-motion: reduce)").matches;
function mul(a,b){return a.map((_,i)=>[0,1,2].map(j=>a[i][0]*b[0][j]+a[i][1]*b[1][j]+a[i][2]*b[2][j]))}
function rotX(a){const c=Math.cos(a),s=Math.sin(a);return[[1,0,0],[0,c,-s],[0,s,c]]}
function rotY(a){const c=Math.cos(a),s=Math.sin(a);return[[c,0,s],[0,1,0],[-s,0,c]]}
function apply(m,p){return[m[0][0]*p[0]+m[0][1]*p[1]+m[0][2]*p[2],
m[1][0]*p[0]+m[1][1]*p[1]+m[1][2]*p[2],m[2][0]*p[0]+m[2][1]*p[1]+m[2][2]*p[2]]}
let down=null;cv.addEventListener("pointerdown",e=>{down=[e.clientX,e.clientY];
cv.setPointerCapture(e.pointerId)});
cv.addEventListener("pointermove",e=>{if(!down)return;const dx=e.clientX-down[0],
dy=e.clientY-down[1];down=[e.clientX,e.clientY];R=mul(rotX(dy*.01),mul(rotY(dx*.01),R))});
cv.addEventListener("pointerup",()=>down=null);
cv.addEventListener("wheel",e=>{e.preventDefault();zoom=Math.min(3,Math.max(.4,
zoom*(e.deltaY<0?1.08:.92)))},{passive:false});
function coords(m,t){const c=m.confs;if(!flex||c.length<2)return c[0];
const n=c.length,span=2*(n-1),ph=((t/1400)%span+span)%span,f=ph<=n-1?ph:span-ph,
i=Math.min(n-2,Math.floor(f)),u=f-i,s=u*u*(3-2*u);
return c[i].map((p,k)=>[p[0]+(c[i+1][k][0]-p[0])*s,p[1]+(c[i+1][k][1]-p[1])*s,
p[2]+(c[i+1][k][2]-p[2])*s])}
function confLabel(m,t){const n=m.confs.length;if(!flex||n<2)return"lowest-energy of "+n+
" conformer"+(n>1?"s":"")+" ("+m.method+")";const span=2*(n-1),ph=((t/1400)%span+span)%span,
f=ph<=n-1?ph:span-ph;return"morphing between "+n+" computed conformers (visual interpolation)"}
let last=0;
function draw(t){const m=items[cur];const dt=t-last;last=t;if(spin)R=mul(rotY(dt*.0007),R);
ctx.clearRect(0,0,W,H);const P=coords(m,t).map(p=>apply(R,p));let ext=1;
for(const p of coords(m,0))ext=Math.max(ext,Math.hypot(p[0],p[1],p[2]));
const sc=Math.min(W*.58,H*.72)/(ext+1.6)*zoom,cx=W*.5,cy=H*.5+10,Dp=ext*5+30;
const prj=p=>{const f=Dp/(Dp-p[2]);return[cx+p[0]*sc*f,cy-p[1]*sc*f,f]};
const rad=z=>style==2?vdw(z)*sc:style==1?.17*sc:vdw(z)*.3*sc;
const q=P.map(prj),L=[];
m.bonds.forEach(([a,b,o])=>{const za=m.atoms[a],zb=m.atoms[b],mid=[(P[a][0]+P[b][0])/2,
(P[a][1]+P[b][1])/2,(P[a][2]+P[b][2])/2],qm=prj(mid);
L.push({z:(P[a][2]+mid[2])/2,k:"b",a:q[a],b:qm,c:colour(za),o,f:(q[a][2]+qm[2])/2});
L.push({z:(P[b][2]+mid[2])/2,k:"b",a:q[b],b:qm,c:colour(zb),o,f:(q[b][2]+qm[2])/2})});
m.atoms.forEach((z,i)=>L.push({z:P[i][2],k:"a",q:q[i],r:rad(z)*q[i][2],c:colour(z)}));
L.sort((u,v)=>u.z-v.z);
const zr=[-ext,ext];
for(const e of L){const dep=Math.min(1,Math.max(0,(e.z-zr[0])/(zr[1]-zr[0])));
ctx.globalAlpha=.55+.45*dep;
if(e.k=="b"){const w=(style==2?0:(style==1?.2:.13))*sc*e.f;if(w<=0)continue;
const dx=e.b[0]-e.a[0],dy=e.b[1]-e.a[1],len=Math.hypot(dx,dy)||1,nx=-dy/len,ny=dx/len;
const offs=e.o==2?[-.6,.6]:e.o==3?[-1.2,0,1.2]:[0];
ctx.strokeStyle=shade(e.c,-.25);ctx.lineCap="round";
for(const s of offs){const ww=e.o>1?w*.5:w;ctx.lineWidth=ww;ctx.beginPath();
ctx.moveTo(e.a[0]+nx*s*w*.9,e.a[1]+ny*s*w*.9);ctx.lineTo(e.b[0]+nx*s*w*.9,e.b[1]+ny*s*w*.9);
ctx.stroke()}}else{const r=Math.max(1.5,e.r);
const g=ctx.createRadialGradient(e.q[0]-r*.35,e.q[1]-r*.35,r*.1,e.q[0],e.q[1],r);
g.addColorStop(0,shade(e.c,.55));g.addColorStop(.5,shade(e.c,0));g.addColorStop(1,shade(e.c,-.5));
ctx.fillStyle=g;ctx.beginPath();ctx.arc(e.q[0],e.q[1],r,0,7);ctx.fill()}}
ctx.globalAlpha=1;
document.getElementById("cl").textContent=confLabel(m,t);
requestAnimationFrame(draw)}
function select(i){cur=i;const m=items[i];document.getElementById("t").textContent=m.name;
document.getElementById("d").textContent=m.detail||"";
document.querySelectorAll(".card").forEach((c,j)=>c.setAttribute("aria-pressed",j==i));
cv.setAttribute("aria-label","3D structure of "+m.name+". Drag to rotate, scroll to zoom.")}
const list=document.getElementById("list");
if(items.length<2)list.style.display="none";
items.forEach((m,i)=>{const b=document.createElement("button");b.className="card";
b.setAttribute("aria-pressed",false);b.setAttribute("role","listitem");
const bd=m.badge?`<span class="rank">${m.badge}</span>`:"";
b.innerHTML=`<b>${bd}${m.name.replace(/</g,"&lt;")}</b><span>${(m.detail||"").replace(/</g,"&lt;")}</span>`;
b.onclick=()=>select(i);list.appendChild(b)});
const sb=document.getElementById("spin"),fb=document.getElementById("flex");
sb.onclick=()=>{spin=!spin;sb.setAttribute("aria-pressed",spin)};
fb.onclick=()=>{flex=!flex;fb.setAttribute("aria-pressed",flex)};
[0,1,2].forEach(s=>{document.getElementById("sty"+s).onclick=()=>{style=s;
[0,1,2].forEach(j=>document.getElementById("sty"+j).setAttribute("aria-pressed",j==s))}});
document.getElementById("reset").onclick=()=>{R=[[1,0,0],[0,1,0],[0,0,1]];zoom=1};
R=mul(rotX(-.35),rotY(.5));if(!reduce){spin=true;sb.setAttribute("aria-pressed",true)}
select(0);requestAnimationFrame(draw);
</script></body></html>"""
