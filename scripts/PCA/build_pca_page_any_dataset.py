"""Build index.html for a results folder of pca_any_dataset_no_LD.R (standard library only).
Usage: python build_pca_page_any_dataset.py <results folder>"""
import csv, json, math, re, sys
from html import escape
from pathlib import Path
O = Path(sys.argv[1])
read = lambda x: list(csv.DictReader(open(O / x, encoding="utf-8")))
val = lambda x: None if x in ("", "NA", "NaN") else float(x)
R, V, C, G = read("pca_coordinates.csv"), read("pca_variance.csv"), read("pca_checks.csv"), read("groups.csv")
I = {r["key"]: r["value"] for r in read("run_info.csv")}
yes = lambda k: I[k] == "TRUE"
num = lambda k: f"{int(I[k]):,}"
pc = lambda x: f"{100 * float(x):g}%"
has_b = yes("has_B")
label = [x for x in I["label"].split("\t") if x not in ("", "NA")]
label_name = I["label_name"].split("\t")
K = ["A_PC1", "A_PC2", "A_PC3", "A_PC4", "B_PC1", "B_PC2"]
D = dict(rows=[[r["IID"], r["FID"], r["set"]] + [None if val(r[k]) is None else round(val(r[k]), 5) for k in K]
               + [round(float(r["called_pct"]), 1), int(r["role"] == "together")] for r in R],
         a=[val(v["A_pct"]) for v in V], b=[val(v["B_pct"]) for v in V], hasB=has_b, labels=list(zip(label, label_name)),
         sets=[[g["set"], "var(--ink)" if g["colour"] == "-1" else f"var(--c{g['colour']})", int(g["shape"])] for g in G])
sets = [g["set"] for g in G if g["kind"] == "axes"]
F = []                                         # findings
if len(sets) > 1:
    for i in (0, 1, 2):
        k = f"A_PC{i+1}"
        m = sorted((sum(v) / len(v), s) for s in sets if (v := [float(r[k]) for r in R if r["set"] == s and r["role"] == "axes"]))
        share = f" ({D['a'][i]:.1f}% of variance)" if D["a"][i] is not None else ""
        r2 = val(C[i]["group_r2"])
        F.append(f"<b>PC{i+1}{share}:</b> the group averages are furthest apart for {escape(m[0][1])} and {escape(m[-1][1])}."
                 + (f" Groups explain {100*r2:.0f}% of the spread on this axis." if r2 is not None else ""))
for lid, lname in list(zip(label, label_name))[:5]:
    me = next(r for r in R if r["IID"] == lid)
    d = lambda r: math.hypot(float(r["A_PC1"]) - float(me["A_PC1"]), float(r["A_PC2"]) - float(me["A_PC2"]))
    near = sorted((r for r in R if r is not me and r["role"] != "together"), key=d)[:5]
    F.append(f"<b>Nearest to {escape(lname)}{'' if lname == lid else ' (' + escape(lid) + ')'} on PC1 and PC2:</b> "
             + ", ".join(escape(f"{r['IID']} ({r['FID']})" if r["FID"] not in ("0", r["IID"]) else r["IID"]) for r in near) + ".")
N = []                                         # notes
if yes("region"): N.append("This is one stretch of one chromosome. It shows how samples group by the DNA inherited there, which can differ from their overall ancestry.")
else: N.append("One chromosome gives a coarser picture than the whole genome.")
if yes("ld_overlap"): N.append(("<b>This region overlaps a known area of long-range linkage,</b>" if yes("region") else "<b>This chromosome includes a known area of long-range linkage,</b>") + " where long blocks of DNA are inherited together. The axes can reflect a few common versions of such a block instead of population history.")
N.append("<b>Variants were not thinned for linkage.</b> Neighbouring variants carry much of the same information, so stretches with long inherited blocks count more heavily in the axes.")
pos = sorted(int(l.split()[3]) for l in open(O / I["bim"], encoding="utf-8"))
gaps = sorted(((y - x, x, y) for x, y in zip(pos, pos[1:]) if y - x > 1e6), reverse=True)
for _, x, y in gaps[:5]: N.append(f"<b>There are no variants from {x/1e6:.2f} to {y/1e6:.2f} Mb</b> in the dataset, so that stretch adds nothing to the result.")
if len(gaps) > 5: N.append(f"There are {len(gaps) - 5} more gaps longer than 1 Mb.")
rs = [val(c["heldout_r"]) for c in C]; sc = [val(c["heldout_scale"]) for c in C]
if None not in rs:
    N.append("Stability test: axes built from half of the samples that shape them, with the other half placed onto them. Agreement with the full analysis (correlation) was " + ", ".join(f"{x:.2f} on PC{i+1}" for i, x in enumerate(rs)) + ". Values near 1 mean a stable axis.")
    if any(x < 0.9 for x in rs): N.append("<b>Do not interpret " + ", ".join(f"PC{i+1}" for i, x in enumerate(rs) if x < 0.9) + ":</b> agreement below 0.90 in the stability test.")
    if has_b: N.append("Placed samples can be pulled toward the centre. In the same test their distances were " + ", ".join(f"{100*x:.0f}% of full size on PC{i+1}" for i, x in enumerate(sc)) + ".")
else: N.append("<b>The stability of the axes was not tested,</b> because fewer than 40 samples shape them.")
if int(I["ref"]) < 50: N.append(f"<b>Only {I['ref']} samples shape the axes,</b> so individual samples can influence them strongly.")
N.append(f"Variants were kept at allele frequency {pc(I['maf'])} or more and at most {pc(I['geno'])} missing. That left {num('nA')} variants for the first analysis" + (f" and {num('nB')} for the second." if has_b else "."))
N.append("Close relatives were not removed. A family can create an axis of its own.")
if I["dropped"] not in ("", "NA"): N.append(f"Left out because more than {pc(I['sample_missing'])} of their genotypes are missing here: " + escape(I["dropped"]) + ".")
li = lambda x: "".join(f"<li>{t}</li>" for t in x)
axes = f"Axes set by {num('ref')} samples." + (" The other samples are placed onto them." if has_b else "")
hidden = [g for g in dict.fromkeys(r["set"] for r in R if r["role"] == "together")]
if hidden: axes += " Not shown here: " + ", ".join(hidden) + "."
bsection = f"""<h2>All {num('samples')} samples together</h2><p class="sub">Separate analysis in which every sample shapes the axes.</p><div class="card" id="p2"></div>""" if has_b else ""
T = r'''<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>@NAME@ PCA: @TITLE@</title><style>
:root{color-scheme:light;--surf:#fff;--page:#f9f9f9;--ink:#191919;--ink2:#666;--grid:#e7e7e7;--axis:#c2c2c2;--line:rgba(11,11,11,.1);--c0:#257de0;--c1:#f47230;--c2:#6a4ce2;--c3:#d28e05;--c4:#00a888;--c5:#e24d8b;--c6:#ec4647;--c7:#008a17}
@media(prefers-color-scheme:dark){:root{color-scheme:dark;--surf:#191919;--page:#0b0b0b;--ink:#efefef;--ink2:#9c9c9c;--grid:#303030;--axis:#474747;--line:rgba(255,255,255,.1);--c0:#338ced;--c1:#e76624;--c2:#9887ef;--c6:#eb6263;--c7:#0aac23}}
*{box-sizing:border-box}body{margin:0;background:var(--page);color:var(--ink);font:16px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif}main{max-width:1040px;margin:auto;padding:40px 20px 80px}h1{font-size:30px;line-height:1.2;margin:0 0 8px}h2{font-size:21px;margin:44px 0 4px}p,li{max-width:74ch}p{margin:8px 0}.sub{color:var(--ink2)}
.card{background:var(--surf);border:1px solid var(--line);border-radius:10px;padding:14px;margin:12px 0;overflow-x:auto}svg{display:block;width:100%;min-width:560px;height:auto}svg text{fill:var(--ink2);font-size:12px}svg text.k{fill:var(--ink);font-size:13px;font-weight:600;paint-order:stroke;stroke:var(--surf);stroke-width:4px}
#bar{position:sticky;top:0;background:var(--page);padding:10px 0;z-index:3;display:flex;flex-wrap:wrap;gap:6px;border-bottom:1px solid var(--grid)}#bar button{font:inherit;font-size:13px;display:flex;align-items:center;gap:6px;background:var(--surf);color:var(--ink);border:1px solid var(--axis);border-radius:16px;padding:3px 11px;cursor:pointer}#bar button[aria-pressed=false]{opacity:.45;text-decoration:line-through}#bar button svg{width:12px;min-width:12px;height:12px}#bar input{font:inherit;font-size:14px;padding:4px 10px;border:1px solid var(--axis);border-radius:7px;background:var(--surf);color:var(--ink);width:220px}
#tip{position:fixed;pointer-events:none;display:none;background:var(--surf);border:1px solid var(--axis);border-radius:7px;padding:7px 10px;font-size:13px;z-index:9;box-shadow:0 3px 12px rgba(0,0,0,.15)}#tip span{display:block;color:var(--ink2)}a{color:#257de0}
table{border-collapse:collapse;font-size:14px;width:100%;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:5px 9px;border-bottom:1px solid var(--grid);white-space:nowrap}.scroll{max-height:460px;overflow:auto}summary{cursor:pointer;color:var(--ink2)}</style></head><body><main>
<h1>@NAME@ PCA: @TITLE@</h1><p class="sub">@NS@ samples, @N1@ variants extracted. Hover over a point to see the sample.</p>
<ul>@FIND@</ul>
<div id="bar"><input id="q" type="search" placeholder="Highlight a sample" aria-label="Highlight a sample or population"></div>
<h2>PC1 and PC2</h2><p class="sub">@AXES@</p><div class="card" id="p0"></div>
<h2>PC3 and PC4</h2><p class="sub">Same analysis, next two axes.</p><div class="card" id="p1"></div>
@BSECTION@
<h2>How to read this</h2><ul>@NOTES@</ul>
<details><summary>Show coordinate table</summary><div class="card scroll" id="tb"></div></details>
<p>Files: <a href="pca_coordinates.csv">coordinates</a>, <a href="pca_A_PC1_PC2.png">PC1–2 image</a>, <a href="pca_A_PC3_PC4.png">PC3–4 image</a>@BLINK@.</p></main><div id="tip"></div><script>
const D=@DATA@;
const S=D.sets,si=Object.fromEntries(S.map((s,i)=>[s[0],i])),off=new Set;
const NS="http://www.w3.org/2000/svg",$=i=>document.getElementById(i),tip=$("tip");
function el(p,t,a,x){const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);if(x!=null)e.textContent=x;p.append(e);return e}
function mark(p,x,y,k,r){const s=S[k],h=s[2],a=h<3?{fill:s[1],stroke:"var(--surf)","stroke-width":.7}:{fill:"none",stroke:s[1],"stroke-width":1.3};a.d=[`M${x-r},${y}a${r},${r} 0 1,0 ${2*r},0a${r},${r} 0 1,0 ${-2*r},0`,`M${x-r*.9},${y-r*.9}h${r*1.8}v${r*1.8}h${-r*1.8}z`,`M${x},${y-r*1.15}l${r*1.1},${r*2}h${-r*2.2}z`,`M${x},${y-r}l${r},${r}l${-r},${r}l${-r},${-r}z`,`M${x-r},${y}h${2*r}M${x},${y-r}v${2*r}M${x-r*.7},${y-r*.7}l${r*1.4},${r*1.4}M${x+r*.7},${y-r*.7}l${-r*1.4},${r*1.4}`,`M${x-r},${y-r}l${2*r},${2*r}M${x+r},${y-r}l${-2*r},${2*r}`][h];return el(p,"path",a)}
const P=[["p0",3,4,D.a,1,2,1],["p1",5,6,D.a,3,4,1],...(D.hasB?[["p2",7,8,D.b,1,2,0]]:[])],lab=D.labels,pc=(k,v)=>"PC"+k+(v[k-1]==null?"":` (${v[k-1].toFixed(1)}% of variance)`);
function tick(a,b){const r=(b-a)/6,m=10**Math.floor(Math.log10(r)),s=[1,2,5,10].map(k=>k*m).find(k=>k>=r),o=[];for(let t=Math.ceil(a/s)*s;t<=b;t+=s)o.push(+t.toFixed(6));return o}
function draw(){const q=$("q").value.trim().toLowerCase();for(const [id,xi,yi,v,a,b,hum] of P){const all=D.rows.filter(r=>!hum||!r[10]),e=i=>{const z=all.map(r=>r[i]),l=z.reduce((m,t)=>Math.min(m,t)),h=z.reduce((m,t)=>Math.max(m,t)),p=(h-l)*.05;return[l-p,h+p]},[x0,x1]=e(xi),[y0,y1]=e(yi),X=t=>64+(t-x0)/(x1-x0)*890,Y=t=>560-(t-y0)/(y1-y0)*545;
$(id).replaceChildren();const s=el($(id),"svg",{viewBox:"0 0 970 610",role:"img","aria-label":`Scatter of PC${a} and PC${b}`});
tick(x0,x1).forEach(t=>{el(s,"line",{x1:X(t),x2:X(t),y1:15,y2:560,stroke:"var(--grid)"});el(s,"text",{x:X(t),y:577,"text-anchor":"middle"},t)});tick(y0,y1).forEach(t=>{el(s,"line",{x1:64,x2:954,y1:Y(t),y2:Y(t),stroke:"var(--grid)"});el(s,"text",{x:58,y:Y(t)+4,"text-anchor":"end"},t)});
el(s,"text",{x:509,y:602,"text-anchor":"middle"},pc(a,v));el(s,"text",{transform:"translate(12 287) rotate(-90)","text-anchor":"middle"},pc(b,v));
const pts=[];[...all].sort((m,n)=>(S[si[m[2]]][2]>2)-(S[si[n[2]]][2]>2)).forEach(r=>{if(off.has(r[2]))return;const x=X(r[xi]),y=Y(r[yi]),hit=q&&(r[0]+" "+r[1]).toLowerCase().includes(q),m=mark(s,x,y,si[r[2]],hit?7:4.2);if(q&&!hit)m.setAttribute("opacity",.15);pts.push({x,y,r})});
for(const [i,n] of lab){const p=pts.find(p=>p.r[0]==i);if(p)el(s,"text",{x:p.x+(p.x>860?-10:10),y:p.y-8,"text-anchor":p.x>860?"end":"start",class:"k"},n)}
const ring=el(s,"circle",{r:9,fill:"none",stroke:"var(--ink)","stroke-width":2,visibility:"hidden"});s.onpointermove=m=>{const c=new DOMPoint(m.clientX,m.clientY).matrixTransform(s.getScreenCTM().inverse());let k,d=300;for(const p of pts){const z=(p.x-c.x)**2+(p.y-c.y)**2;if(z<d){d=z;k=p}}ring.setAttribute("visibility",k?"visible":"hidden");tip.style.display=k?"block":"none";if(k){ring.setAttribute("cx",k.x);ring.setAttribute("cy",k.y);tip.replaceChildren();const h=document.createElement("b");h.textContent=k.r[0];tip.append(h);[k.r[1],k.r[2],k.r[9]+"% of variants called"].forEach(t=>{const z=document.createElement("span");z.textContent=t;tip.append(z)});tip.style.left=Math.min(m.clientX+14,innerWidth-tip.offsetWidth-8)+"px";tip.style.top=Math.min(m.clientY+14,innerHeight-tip.offsetHeight-8)+"px"}};s.onpointerleave=()=>{tip.style.display="none";ring.setAttribute("visibility","hidden")}}}
S.forEach((s,i)=>{const b=document.createElement("button");b.setAttribute("aria-pressed","true");mark(el(b,"svg",{viewBox:"0 0 12 12"}),6,6,i,4.5);b.append(s[0]);b.onclick=()=>{off.has(s[0])?off.delete(s[0]):off.add(s[0]);b.setAttribute("aria-pressed",!off.has(s[0]));draw()};$("bar").insertBefore(b,$("q"))});$("q").oninput=draw;draw();
const t=document.createElement("table"),h=t.createTHead().insertRow();["Sample","Population","Group","PC1","PC2","PC3","PC4"].forEach(x=>{const c=document.createElement("th");c.textContent=x;h.append(c)});const tb=t.createTBody();D.rows.forEach(r=>{const w=tb.insertRow();r.slice(0,7).forEach(c=>w.insertCell().textContent=c)});$("tb").append(t);
</script></body></html>'''
values = {"NAME": escape(I["name"]), "TITLE": escape(I["title"]), "NS": num("samples"), "N1": num("extracted"), "AXES": escape(axes),
          "FIND": li(F), "NOTES": li(N), "BSECTION": bsection,
          "BLINK": ', <a href="pca_B_PC1_PC2.png">all-samples image</a>' if has_b else "",
          "DATA": json.dumps(D).replace("<", "\\u003c")}
T = re.sub("@(" + "|".join(values) + ")@", lambda m: values[m[1]], T)
(O / "index.html").write_text(T, encoding="utf-8")
