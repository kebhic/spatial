// Atelier du chapitre 7 d'ECO2 : jusqu'où va un choc, selon la matrice.
(async function(){
const base=document.querySelector('script[src$="eco2-07.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i);
const [C,T]=await Promise.all(['carte.json','eco2-03.json'].map(async f=>(await fetch(new URL(f,base))).json())),n=T.length,M=$('cx-svg'),[x0,y0,x1,y1]=C.boite;
const el=(t,a)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);M.appendChild(e);return e},rad=x=>x*Math.PI/180,km=(a,b)=>2*6371*Math.asin(Math.sqrt(Math.sin(rad(b[1]-a[1])/2)**2+Math.cos(rad(a[1]))*Math.cos(rad(b[1]))*Math.sin(rad(b[0]-a[0])/2)**2));
const D=T.map(a=>T.map(b=>km(a.q,b.q))),O=D.map((r,i)=>r.map((x,j)=>[x,j]).filter(z=>z[1]!==i).sort((a,b)=>a[0]-b[0]).map(z=>z[1]));
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);el('path',{class:'di-pays',d:C.pays});const F=el('path',{class:'kn-fond'}),R=el('path',{class:'kn-rec'});
const P=T.map((t,i)=>{const c=el('circle',{cx:t.x,cy:t.y}),u=document.createElementNS(NS,'title');u.textContent=t.n;c.appendChild(u);c.addEventListener('click',()=>{$('cx-src').value=i;voir()});return c});
T.map((t,i)=>[t.n,i]).sort((a,b)=>a[0].localeCompare(b[0],'fr')).forEach(([t,i])=>$('cx-src').add(new Option(t,i)));$('cx-src').value=T.findIndex(t=>t.n==='Tamanrasset');
const seg=(i,j)=>`M${T[i].x} ${T[i].y}L${T[j].x} ${T[j].y}`;
function parcours(s,V){const d=[];d[s]=0;const f=[s];while(f.length){const i=f.shift();for(const j of V[i])if(d[j]===undefined){d[j]=d[i]+1;f.push(j)}}return d}
function voir(){const r=$('cx-regle').value,s=+$('cx-src').value,p=$('cx-p'),bloc=$('cx-bloc');bloc.hidden=r==='cont';
 if(p.dataset.r!==r){p.dataset.r=r;if(r==='seuil'){p.min=50;p.max=750;p.step=10;p.value=100}else{p.min=1;p.max=10;p.step=1;p.value=4}}
 const v=+p.value;$('cx-lab').textContent=r==='seuil'?`Seuil = ${v} km`:`Nombre k = ${v}`;
 const V=r==='cont'?C.wilayas.map(w=>w.v):r==='seuil'?D.map((l,i)=>l.map((x,j)=>j).filter(j=>j!==i&&l[j]<=v)):O.map(o=>o.slice(0,v)); // V[i] : ceux que i regarde
 const E=T.map((_,j)=>T.map((_,i)=>i).filter(i=>V[i].includes(j))),U=V.map((a,i)=>[...new Set([...a,...E[i]])]); // E[j] : ceux qui regardent j
 const d=parcours(s,E),at=T.map((_,i)=>i).filter(i=>i!==s&&d[i]!==undefined);let vu=new Set,mo=0;T.forEach((_,i)=>{if(!vu.has(i)){mo++;parcours(i,U).forEach((x,j)=>vu.add(j))}});const iso=U.filter(a=>!a.length).length;
 F.setAttribute('d',V.map((a,i)=>a.map(j=>seg(i,j)).join('')).join(''));R.setAttribute('d',V.map((a,i)=>a.filter(j=>d[j]!==undefined&&d[i]===d[j]+1).map(j=>seg(i,j)).join('')).join(''));
 P.forEach((c,i)=>{c.setAttribute('r',i===s?8:d[i]!==undefined?5.5:4.5);c.setAttribute('class',i===s?'di-src':d[i]!==undefined?'di-w':'cx-non')});
 const g=(k,a,b)=>k?`${k} ${k>1?b:a}`:`aucune ${a}`,etapes=Math.max(0,...at.map(i=>d[i]));
 $('cx-texte').textContent=(at.length?`Un choc à ${T[s].n} atteint ${g(at.length,'autre wilaya','autres wilayas')}, en ${etapes} étape${etapes>1?'s':''} au plus.`:`Un choc à ${T[s].n} ne sort pas de la wilaya.`)+` Dans tout le pays : ${mo} morceau${mo>1?'x':''}, ${g(iso,'wilaya isolée','wilayas isolées')}.`}
['cx-regle','cx-src','cx-p'].forEach(i=>$(i).addEventListener('input',voir));voir();
})();
