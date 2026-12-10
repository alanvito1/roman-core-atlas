"""Builds the web locator (single HTML file, no server, no external dependencies) for the Roman Galactic Center catalog.

Features: pan/zoom, search (RA,Dec in degrees or sexagesimal; l,b; Roman id; Gaia source_id), click/hover showing all
fields, color by F158 magnitude / F158-F213 color / Gaia counterpart, magnitude filters, screening layers
(bright IR sources without Gaia, color outliers), exports the current view to CSV. Output: locator/index.html (tracked in git; ~16 MB).
Usage: python scripts/build_locator.py
"""
import json, os
import numpy as np, pandas as pd

HTML = r"""<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Roman Locator · Galactic Center</title>
<style>body{margin:0;font:13px system-ui,sans-serif;background:#0b0d12;color:#dde}#bar{padding:6px 10px;background:#161a24;display:flex;flex-wrap:wrap;gap:8px;align-items:center}
input,select,button{background:#222836;color:#dde;border:1px solid #394055;border-radius:4px;padding:3px 6px}input[type=text]{width:230px}
#c{display:block;cursor:crosshair}#info{position:absolute;right:8px;top:70px;background:#161a24e6;border:1px solid #394055;padding:8px;max-width:330px;font-size:12px;white-space:pre-wrap}
#st{margin-left:auto;opacity:.7}</style></head><body>
<div id="bar"><b>Roman · Galactic Center</b>
<input id="q" type="text" placeholder="RA Dec | l,b | roman_gc_f158_000123 | Gaia id"><button id="go">go</button>
<label>color by <select id="col"><option value="mag">F158 mag</option><option value="color">F158−F213</option><option value="gaia">Gaia</option></select></label>
<label>F158 ≤ <input id="mmax" type="number" value="23" step="0.5" style="width:52px"></label>
<label><input type="checkbox" id="l1"> bright IR without Gaia</label><label><input type="checkbox" id="l2"> color outliers</label>
<label><input type="checkbox" id="l3"> most regular clumps</label><select id="cj"><option value="">jump to clump…</option></select><label><input type="checkbox" id="gr" checked> grid</label><button id="csv">export view</button><span id="st"></span></div>
<canvas id="c"></canvas><div id="info" hidden></div>
<script>
const D=__DATA__;const N=D.ra.length,ra0=D.ra0,de0=D.dec0,K=Math.cos(de0*Math.PI/180);
const X=new Float32Array(N),Y=new Float32Array(N);for(let i=0;i<N;i++){X[i]=-(D.ra[i]-ra0)*K*3600;Y[i]=(D.dec[i]-de0)*3600;}  // arcsec, east to the left
const col=document.getElementById('col'),mmax=document.getElementById('mmax'),cv=document.getElementById('c'),cx=cv.getContext('2d'),info=document.getElementById('info');let W,H,sc=1.6,ox=0,oy=0; // px per arcsec
function rs(){W=cv.width=innerWidth;H=cv.height=innerHeight-cv.getBoundingClientRect().top-4;draw()}addEventListener('resize',rs);
const gx=a=>W/2+(a-ox)*sc,gy=b=>H/2-(b-oy)*sc;
function ramp(t){t=Math.max(0,Math.min(1,t));const r=Math.round(255*Math.min(1,t*2)),g=Math.round(255*Math.max(0,Math.min(1,t*2-.5))),b=Math.round(255*Math.max(0,1-t*2.5)+90*t);return`rgb(${r},${g},${b})`}
function draw(){cx.fillStyle='#0b0d12';cx.fillRect(0,0,W,H);const mode=col.value,mm=+mmax.value,l1=document.getElementById('l1').checked,l2=document.getElementById('l2').checked;let n=0;
 for(let i=0;i<N;i++){const px=gx(X[i]),py=gy(Y[i]);if(px<-3||px>W+3||py<-3||py>H+3)continue;const m=D.m[i];if(m>mm)continue;n++;
  let c;if(mode==='mag')c=ramp((23-m)/10);else if(mode==='color'){const q=D.c[i];c=(q>-90)?ramp((q-.5)/2.2):'#444'}else c=(D.f[i]&8)?'#4cf':'#777';
  const r=Math.max(.6,Math.min(5,(23-m)*.25*Math.min(2,sc/1.5)));cx.fillStyle=c;cx.fillRect(px-r/2,py-r/2,r,r)}
 cx.lineWidth=1.5;if(l1)for(let i=0;i<N;i++)if(D.f[i]&1){const px=gx(X[i]),py=gy(Y[i]);if(px>0&&px<W&&py>0&&py<H){cx.strokeStyle='#fd0';cx.strokeRect(px-4,py-4,8,8)}}
 if(l2)for(let i=0;i<N;i++)if(D.f[i]&6){const px=gx(X[i]),py=gy(Y[i]);if(px>0&&px<W&&py>0&&py<H){cx.strokeStyle=(D.f[i]&2)?'#4af':'#f64';cx.beginPath();cx.arc(px,py,6,0,6.3);cx.stroke()}}
 if(document.getElementById('l3').checked&&D.cl)for(const c of D.cl){const px=gx(-(c[0]-ra0)*K*3600),py=gy((c[1]-de0)*3600);if(px>-50&&px<W+50&&py>-50&&py<H+50){cx.strokeStyle='#f0f';cx.lineWidth=1.5;cx.beginPath();cx.arc(px,py,Math.max(10,c[2]*sc+8),0,6.3);cx.stroke();cx.fillStyle='#f0f';cx.fillText('#'+c[4],px+Math.max(10,c[2]*sc+8)+3,py)}}
 if(document.getElementById('gr').checked){cx.strokeStyle='#ffffff22';cx.fillStyle='#ffffff77';const step=sc>6?10:sc>2?30:120;for(let a=Math.ceil((ox-W/2/sc)/step)*step;a<ox+W/2/sc;a+=step){cx.beginPath();cx.moveTo(gx(a),0);cx.lineTo(gx(a),H);cx.stroke();cx.fillText((ra0-a/3600/K).toFixed(4)+'°',gx(a)+2,12)}
  for(let b=Math.ceil((oy-H/2/sc)/step)*step;b<oy+H/2/sc;b+=step){cx.beginPath();cx.moveTo(0,gy(b));cx.lineTo(W,gy(b));cx.stroke();cx.fillText((de0+b/3600).toFixed(4)+'°',2,gy(b)-2)}}
 cx.fillStyle='#fff';cx.fillRect(10,H-16,sc*60,3);cx.fillText("60″",10,H-20);st.textContent=n+' sources in view · '+(60/sc/60).toFixed(2)+'′/100px'}
const st=document.getElementById('st');let drag=null;
cv.onmousedown=e=>{drag=[e.clientX,e.clientY,ox,oy,false]};addEventListener('mouseup',e=>{if(drag&&!drag[4])pick(e);drag=null});
cv.onmousemove=e=>{if(drag){const dx=e.clientX-drag[0],dy=e.clientY-drag[1];if(Math.abs(dx)+Math.abs(dy)>3)drag[4]=true;ox=drag[2]-dx/sc;oy=drag[3]+dy/sc;draw()}};
cv.onwheel=e=>{e.preventDefault();const f=e.deltaY<0?1.25:.8,rc=cv.getBoundingClientRect(),ax=ox+(e.clientX-rc.left-W/2)/sc,ay=oy-(e.clientY-rc.top-H/2)/sc;sc=Math.max(.2,Math.min(80,sc*f));ox=ax-(e.clientX-rc.left-W/2)/sc;oy=ay+(e.clientY-rc.top-H/2)/sc;draw()};
function show(i){const g=D.gid[i]||'';info.hidden=false;info.textContent=`${D.id[i]}\nRA ${D.ra[i].toFixed(6)}  Dec ${D.dec[i].toFixed(6)}\nl ${D.l[i].toFixed(5)}  b ${D.b[i].toFixed(5)}\nF158 ${D.m[i].toFixed(2)} AB   F158−F213 ${D.c[i]>-90?D.c[i].toFixed(2):'—'}\nF129−F184 ${D.c2[i]>-90?D.c2[i].toFixed(2):'—'}\nsignificance ${D.s[i]}σ  quality ${D.q[i]}\nGaia: ${g?g+'  G='+D.gG[i]:'no counterpart (≤0.15″)'}\nlayers: ${(D.f[i]&1?'bright IR without Gaia ':'')+(D.f[i]&2?'blue outlier ':'')+(D.f[i]&4?'red outlier':'')||'—'}`;
 ox=X[i];oy=Y[i];draw();cx.strokeStyle='#0f0';cx.lineWidth=2;cx.strokeRect(gx(X[i])-9,gy(Y[i])-9,18,18)}
function pick(e){const rc=cv.getBoundingClientRect(),mx=(e.clientX-rc.left-W/2)/sc+ox,my=-(e.clientY-rc.top-H/2)/sc+oy;let b=-1,bd=1e9;for(let i=0;i<N;i++){if(D.m[i]>+mmax.value)continue;const d=(X[i]-mx)**2+(Y[i]-my)**2;if(d<bd){bd=d;b=i}}if(b>=0&&Math.sqrt(bd)*sc<14){showNoMove(b)}}
function showNoMove(i){const ox0=ox,oy0=oy;show(i);ox=ox0;oy=oy0;draw();cx.strokeStyle='#0f0';cx.lineWidth=2;cx.strokeRect(gx(X[i])-9,gy(Y[i])-9,18,18)}
function parseq(s){const p=s.trim().split(/[\s,]+/);const h=v=>{if(v.includes(':')){const q=v.split(':').map(Number),sg=v.trim().startsWith('-')?-1:1;return sg*(Math.abs(q[0])+q[1]/60+(q[2]||0)/3600)}return +v};return[h(p[0]),h(p[1])]}
document.getElementById('go').onclick=()=>{const q=document.getElementById('q').value.trim();if(!q)return;
 if(/^roman_gc/.test(q)){const i=D.id.indexOf(q);if(i>=0)return show(i);return alert('id not found')}
 if(/^\d{15,}$/.test(q)){const i=D.gid.indexOf(q);if(i>=0)return show(i);return alert('Gaia id is not in the patch')}
 let [a,b]=parseq(q);if(a===undefined||isNaN(a)||isNaN(b))return alert('format: "266.41 -29.00", "17:45:40.0 -29:00:28", or id');
  ox=-(a-ra0)*K*3600;oy=(b-de0)*3600;sc=8;draw()};
document.getElementById('csv').onclick=()=>{let s='id,ra,dec,F158,col_F158_F213,gaia_source_id\n';for(let i=0;i<N;i++){const px=gx(X[i]),py=gy(Y[i]);if(px>=0&&px<=W&&py>=0&&py<=H&&D.m[i]<=+mmax.value)s+=`${D.id[i]},${D.ra[i]},${D.dec[i]},${D.m[i]},${D.c[i]>-90?D.c[i]:''},${D.gid[i]||''}\n`}
 const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([s]));a.download='view.csv';a.click()};
const cj=document.getElementById('cj');if(D.cl)for(const c of D.cl){const o=document.createElement('option');o.value=c[4];o.textContent='#'+c[4]+' · N='+c[3]+' · '+c[5]+' · p='+c[6];cj.appendChild(o)}
cj.onchange=()=>{const c=D.cl.find(v=>v[4]==+cj.value);if(!c)return;document.getElementById('l3').checked=true;ox=-(c[0]-ra0)*K*3600;oy=(c[1]-de0)*3600;sc=Math.max(6,Math.min(40,120/Math.max(c[2],1)));info.hidden=false;info.textContent=['Clump #'+c[4]+'  N='+c[3]+'  radius '+c[2].toFixed(1)+'″','best pattern: '+c[5]+'  (p='+c[6]+')','NOT significant after correcting for the number of clumps tested:','consistent with random arrangements (docs/CLUMPS.md).'].join(String.fromCharCode(10));draw()};
for(const id of['col','mmax','l1','l2','l3','gr'])document.getElementById(id).onchange=draw;rs();
</script></body></html>"""


def main():
    d = pd.read_parquet("outputs/catalog/release/gc_roman_v1.parquet").reset_index(drop=True)
    br = pd.read_csv("outputs/catalog/release/gc_ir_bright_no_gaia.csv", usecols=["id"]); co = pd.read_csv("outputs/catalog/release/gc_color_outliers.csv", usecols=["id", "col_z_local"])
    f = np.zeros(len(d), int); f[d.id.isin(br.id).to_numpy()] |= 1
    zmap = dict(zip(co.id, co.col_z_local)); z = d.id.map(zmap); f[(z < 0).fillna(False).to_numpy()] |= 2; f[(z > 0).fillna(False).to_numpy()] |= 4
    f[d.gaia_source_id.notna().to_numpy()] |= 8
    nz = lambda s, nd: [(-99 if pd.isna(v) else round(float(v), nd)) for v in s]
    data = dict(ra0=float(d.ra.median()), dec0=float(d.dec.median()), id=d.id.tolist(), ra=[round(v, 6) for v in d.ra], dec=[round(v, 6) for v in d.dec],
                l=[round(v, 5) for v in d.l.where(d.l < 180, d.l - 360)], b=[round(v, 5) for v in d.b], m=nz(d.ab_f158, 2), c=nz(d.col_f158_f213, 2), c2=nz(d.col_f129_f184, 2),
                s=[round(float(v), 1) for v in d.det_significance], q=d.quality.astype(int).tolist(), f=f.tolist(),
                gid=[str(int(v)) if pd.notna(v) else "" for v in d.gaia_source_id], gG=nz(d.gaia_G, 2))
    if os.path.exists("outputs/clumps/clumps.csv"):
        cl = pd.read_csv("outputs/clumps/clumps.csv").head(20)
        data["cl"] = [[round(float(r.ra), 6), round(float(r.dec), 6), round(float(r.radius_arcsec), 1), int(r.n), int(r["rank"]), r.best_pattern, round(float(r.p_clump), 4)] for _, r in cl.iterrows()]
    os.makedirs("locator", exist_ok=True)
    open("locator/index.html", "w", encoding="utf8").write(HTML.replace("__DATA__", json.dumps(data, separators=(",", ":"))))
    print(f"locator/index.html: {os.path.getsize('locator/index.html')/1e6:.1f} MB, {len(d)} sources")


if __name__ == "__main__":
    main()
