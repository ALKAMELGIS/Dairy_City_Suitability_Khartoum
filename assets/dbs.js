/* Shared pieces for the landing page, the story and the map of the Dairy City study (Khartoum State, Sudan).
   Palette: suitability ramp red → orange → yellow → light green → green (as in Fig. 4 of the paper), Nile blue for water,
   vermilion star for the selected core, white stars for candidate regions. */
(function(){
const C={bg:"#eceff1",ink:"#16212b",ink2:"#53606b",ink3:"#8a95a0",line:"#d3dbe2",
  GD:"#2e9d3a",GL:"#8cc43f",YE:"#f6c500",OR:"#f39021",RD:"#e0301e",blue:"#0072B2",rec:"#D55E00",grey:"#9aa3ab",navy:"#1f4e79",settle:"#4d5257",
  nile:"#3d8bd9",khor:"#1565c0",flood:"#2b6cb0"};
const RAMP=[C.GD,C.GL,C.YE,C.OR,C.RD];          // good → bad (exposure, residents reached, risk)
const SUIT=[C.RD,C.OR,C.YE,C.GL,C.GD];          // suitability 1 (very low) → 5 (very high)
const rcol=k=>RAMP[Math.max(0,Math.min(4,k))];
const scol=k=>k>1?SUIT[k-1]:k===1?"#c9cfd4":"#e4e7ea";
const ecol=k=>k>0?RAMP[k-1]:"#eef1f3";
const kcol=k=>[ "#eef1f3",C.GD,C.YE,C.OR,C.RD][k]||"#eef1f3";
async function load(base){const r=await fetch(base+"data/dairy.json");const D=await r.json();D.byRank=Object.fromEntries(D.regions.map(s=>[s.rank,s]));return D}
/* suitability index from the eleven criterion scores of a hexagon and a weight vector */
function sidx(s,w){let a=0,t=0;for(let i=0;i<w.length;i++){a+=w[i]*s[i];t+=w[i]}return a/t}
function scls(v,br){let k=1;for(const b of br)if(v>b)k++;return k}
function glow(svg,id){const f=svg.append("defs").append("filter").attr("id",id).attr("x","-30%").attr("y","-30%").attr("width","160%").attr("height","160%");
  f.append("feGaussianBlur").attr("stdDeviation",16);return `url(#${id})`}
const TILE_={light:"https://server.arcgisonline.com/ArcGIS/rest/services/Canvas/World_Light_Gray_Base/MapServer/tile/{z}/{y}/{x}",dark:"https://server.arcgisonline.com/ArcGIS/rest/services/Canvas/World_Dark_Gray_Base/MapServer/tile/{z}/{y}/{x}"};
const theme=()=>document.documentElement.dataset.theme==="light"?"light":"dark";
(function(){let t=null;try{t=localStorage.getItem("db_theme")}catch(e){}document.documentElement.dataset.theme=t==="light"?"light":"dark";
  const src=document.currentScript&&document.currentScript.src;if(src){const l=document.createElement("link");l.rel="stylesheet";l.href=src.replace(/dbs\.js.*$/,"theme.css?v=3");document.head.appendChild(l)}})();
const ICON={dark:'<svg viewBox="0 0 24 24" aria-hidden="true"><path fill="currentColor" d="M20.7 14.6A8.5 8.5 0 0 1 9.4 3.3a8.5 8.5 0 1 0 11.3 11.3z"/></svg>',
  light:'<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="4.2" fill="currentColor"/><g stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M12 2.5v2.2M12 19.3v2.2M2.5 12h2.2M19.3 12h2.2M5.3 5.3l1.6 1.6M17.1 17.1l1.6 1.6M5.3 18.7l1.6-1.6M17.1 6.9l1.6-1.6"/></g></svg>'};
function setTheme(t){document.documentElement.dataset.theme=t;try{localStorage.setItem("db_theme",t)}catch(e){}
  document.querySelectorAll('image[href*="_Gray_Base"]').forEach(i=>i.setAttribute("href",i.getAttribute("href").replace(/World_(Light|Dark)_Gray_Base/,t==="light"?"World_Light_Gray_Base":"World_Dark_Gray_Base")));
  const m=document.querySelector('meta[name=theme-color]');if(m)m.content=t==="light"?"#f4f6f8":"#0b1116";themeBtn();dispatchEvent(new Event("themechange"))}
function themeBtn(){let b=document.getElementById("thm");if(!b){const ref=document.getElementById("langb");if(!ref)return;b=document.createElement("button");b.id="thm";b.type="button";b.className="thm";ref.parentNode.insertBefore(b,ref);b.onclick=()=>setTheme(theme()==="light"?"dark":"light")}
  const ar=document.documentElement.lang==="ar",t=theme(),nxt=t==="light"?"dark":"light";b.innerHTML=ICON[nxt];
  b.title=b.ariaLabel=ar?(nxt==="dark"?"الوضع الداكن":"الوضع الفاتح"):(nxt==="dark"?"Dark mode":"Light mode")}
document.addEventListener("DOMContentLoaded",()=>{themeBtn();const m=document.querySelector('meta[name=theme-color]');if(m)m.content=theme()==="light"?"#f4f6f8":"#0b1116"});
function tiles(g,proj,w,h,t){
  t=t||d3.zoomIdentity;const S=proj.scale(),[tx,ty]=proj.translate();
  const W=2*Math.PI*S*t.k,z=Math.max(0,Math.min(16,Math.ceil(Math.log2(W/256)))),n=2**z,ts=W/n;
  const ox=t.k*(tx-Math.PI*S)+t.x,oy=t.k*(ty-Math.PI*S)+t.y,L=[];
  for(let i=Math.floor(-ox/ts);i<=Math.floor((w-ox)/ts);i++)for(let j=Math.floor(-oy/ts);j<=Math.floor((h-oy)/ts);j++){
    if(j<0||j>=n)continue;const x=((i%n)+n)%n;L.push({k:`${z}/${x}/${j}`,z,x,y:j,i})}
  const bs=ts/t.k,bx=tx-Math.PI*S,by=ty-Math.PI*S;
  g.selectAll("image").data(L,d=>d.k).join(e=>e.append("image").attr("href",d=>TILE_[theme()].replace("{z}",d.z).replace("{x}",d.x).replace("{y}",d.y))
      .attr("preserveAspectRatio","none").style("opacity",0).call(e=>e.transition().duration(300).style("opacity",1)))
    .attr("x",d=>bx+d.i*bs-.25/t.k).attr("y",d=>by+d.y*bs-.25/t.k).attr("width",bs+.5/t.k).attr("height",bs+.5/t.k);
}
function basemap(g,proj,path,loc,w,h,id){
  const tg=g.append("g").attr("class","tiles").style("filter","grayscale(1) contrast(.92)");tiles(tg,proj,w,h);
  g.append("path").attr("d",`M-20000,-20000H20000V20000H-20000Z`+path(loc)).attr("fill-rule","evenodd").attr("fill","#eceff1").attr("opacity",.55);
  const gl=glow(g,id);g.append("path").datum(loc).attr("d",path).attr("fill","none").attr("stroke","#1d2a2a").attr("stroke-width",6).attr("opacity",.10).attr("filter",gl);
  g.append("path").datum(loc).attr("d",path).attr("fill","#fff").attr("fill-opacity",.18).attr("stroke","#5f6b72").attr("stroke-width",1.1).attr("vector-effect","non-scaling-stroke");
  return tg;
}
function credit(sel){sel.html('Basemap: Esri, HERE, Garmin, © <a href="https://www.openstreetmap.org/copyright" target="_blank" rel="noopener">OpenStreetMap</a> contributors')}
/* plant symbols: existing = blue factory square; proposed = vermilion star; candidate = white star */
function plant(g,x,y,o){o=o||{};const s=o.size||15,h=s/2;const G=g.append("g").attr("class","sym").attr("transform",`translate(${x},${y})`);
  G.append("rect").attr("x",-h-1.5).attr("y",-h-1.5).attr("width",s+3).attr("height",s+3).attr("fill","#fff").attr("opacity",.85);
  G.append("rect").attr("x",-h).attr("y",-h).attr("width",s).attr("height",s).attr("fill",C.blue).attr("stroke","#fff");
  G.append("path").attr("d",`M${-h+3},${h-3}V${-h*.1}l${s*.22},${-s*.18}v${s*.18}l${s*.22},${-s*.18}v${s*.18}l${s*.22},${-s*.18}V${h-3}Z`).attr("fill","#fff");return G}
function star(g,x,y,o){o=o||{};const rec=!!o.rec,a=o.area||(rec?300:95);const G=g.append("g").attr("class","sym").attr("transform",`translate(${x},${y})`);
  const p=d3.symbol(d3.symbolStar,a)();
  if(rec){G.append("path").attr("d",p).attr("fill","none").attr("stroke","#fff").attr("stroke-width",4).attr("stroke-linejoin","round");
    G.append("path").attr("d",p).attr("fill",o.col||C.rec).attr("stroke","#1a1a1a").attr("stroke-width",.8).attr("stroke-linejoin","round")}
  else G.append("path").attr("d",p).attr("fill","#fff").attr("stroke",o.col||C.grey).attr("stroke-width",1.2).attr("stroke-linejoin","round");return G}
const SIG_CSS=`.sig{display:inline-flex;align-items:center;gap:10px;font:600 13px var(--sans,system-ui);color:#53606b;flex-wrap:wrap}
.sig .who b{color:#16212b;font-weight:700}.sig .ic{display:inline-flex;gap:6px}
.sig .ic a{width:26px;height:26px;display:inline-grid;place-items:center;border:1px solid #d3dbe2;background:#fff;color:#16212b;transition:background .2s,color .2s,border-color .2s}
.sig .ic a:hover{background:#0A66C2;border-color:#0A66C2;color:#fff}.sig .ic a.cv:hover{background:#16212b;border-color:#16212b}
.sig .ic svg{width:14px;height:14px;display:block}.sig a:focus-visible{outline:2px solid #0072B2;outline-offset:2px}`;
function sig(el){
  if(!document.getElementById("sigcss")){const st=document.createElement("style");st.id="sigcss";st.textContent=SIG_CSS;document.head.appendChild(st)}
  const ar=document.documentElement.lang==="ar";
  const who=ar?'© 2026 <b>محمد الكامل</b> · أخصائي أول نظم معلومات جغرافية':'© 2026 <b>Mohamed Alkamel</b> · Senior GIS Specialist';
  const li='<svg viewBox="0 0 24 24" aria-hidden="true"><path fill="currentColor" d="M4.98 3.5a2.5 2.5 0 1 1 0 5 2.5 2.5 0 0 1 0-5zM3 9.75h4V21H3zM9.5 9.75h3.8v1.6h.06c.53-1 1.83-2.05 3.77-2.05 4.03 0 4.77 2.65 4.77 6.1V21h-4v-5c0-1.2-.02-2.73-1.66-2.73-1.67 0-1.92 1.3-1.92 2.64V21h-4z"/></svg>';
  const cv='<svg viewBox="0 0 24 24" aria-hidden="true"><path fill="none" stroke="currentColor" stroke-width="1.8" d="M12 12a4 4 0 1 0 0-8 4 4 0 0 0 0 8zM4 21c.6-3.9 3.9-6 8-6s7.4 2.1 8 6"/></svg>';
  el.innerHTML=`<span class="sig"><span class="who">${who}</span><span class="ic"><a href="https://www.linkedin.com/in/alkamelgis/" target="_blank" rel="noopener" title="LinkedIn" aria-label="${ar?"حساب لينكدإن":"LinkedIn profile"}">${li}</a><a class="cv" href="https://alkamelgis.github.io/Resume/" target="_blank" rel="noopener" title="${ar?"السيرة الذاتية":"Résumé"}" aria-label="${ar?"السيرة الذاتية":"Résumé and profile"}">${cv}</a></span></span>`;
}
const fmt=(v,d=1)=>v.toLocaleString("en-US",{minimumFractionDigits:d,maximumFractionDigits:d});
const fint=v=>Math.round(v).toLocaleString("en-US");
function lang(){let q=new URLSearchParams(location.search).get("lang"),s=null;try{s=localStorage.getItem("db_lang")}catch(e){}
  const L=(q||s)==="ar"?"ar":"en";try{localStorage.setItem("db_lang",L)}catch(e){}document.documentElement.lang=L;document.documentElement.dir=L==="ar"?"rtl":"ltr";return L}
function switchLang(L){try{localStorage.setItem("db_lang",L==="ar"?"en":"ar")}catch(e){}const u=new URL(location.href);u.searchParams.set("lang",L==="ar"?"en":"ar");location.replace(u.toString())}
/* the eight constraints, in the order of the constraint layer (first rule wins) */
const CONS=[["#2b6cb0","Flood-prone land","أراضٍ معرّضة للفيضانات","flood_prone"],["#b08968","Village buffer 1 km","نطاق حماية القرى 1 كم","village_buffer"],
 ["#8d6e63","Urban core buffer 3 km","نطاق حماية المراكز الحضرية 3 كم","urban_core_buffer"],["#4d5257","Built-up land","أراضٍ مبنية","built_up"],
 ["#7fb3d5","Nile riparian strip 1 km","الشريط الضفافي للنيل 1 كم","nile_riparian_buffer"],["#1f4e79","Water and wetland","مسطحات مائية وأراضٍ رطبة","water_or_wetland"],
 ["#a0522d","Slope above 8%","انحدار يتجاوز 8%","steep_slope"],["#2e7d32","Forest","غابات","forest"]];
/* the eleven AHP criteria, in the order of D.ahp.keys */
const CRIT=[["C1","Proximity to Nile water","القرب من مياه النيل","env"],["C2","Flood safety","الأمان من الفيضانات","env"],["C3","Distance to urban markets","البعد عن الأسواق الحضرية","soc"],
 ["C4","Road access","إمكانية الوصول بالطرق","soc"],["C5","Heat stress","الإجهاد الحراري","env"],["C6","Fodder land within 10 km","أراضي الأعلاف ضمن 10 كم","env"],
 ["C7","Slope","الانحدار","phy"],["C8","Land-use conflict","تعارض استخدامات الأراضي","phy"],["C9","Soil","التربة","phy"],
 ["C10","Power grid proximity","القرب من شبكة الكهرباء","soc"],["C11","Labour within 20 km","العمالة المتاحة ضمن 20 كم","soc"]];
const GRPS={env:["Environment and resources","البيئة والموارد"],soc:["Socio-economic and access","العوامل الاجتماعية والاقتصادية وإمكانية الوصول"],phy:["Physical and engineering","العوامل الطبيعية والهندسية"]};
window.DB={theme,setTheme,themeBtn,sig,tiles,basemap,credit,C,RAMP,SUIT,rcol,scol,ecol,kcol,load,plant,star,glow,fmt,fint,lang,switchLang,sidx,scls,CONS,CRIT,GRPS};
})();
