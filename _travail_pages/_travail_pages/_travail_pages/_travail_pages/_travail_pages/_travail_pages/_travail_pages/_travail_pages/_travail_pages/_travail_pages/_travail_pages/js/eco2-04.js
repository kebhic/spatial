// Atelier du chapitre 4 d'ECO2 : les k plus proches voisins des 48 chefs-lieux.
(async function(){
const base=document.querySelector('script[src$="eco2-04.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i);
const [C,T]=await Promise.all(['carte.json','eco2-03.json'].map(async f=>(await fetch(new URL(f,base))).json())),n=T.length,M=$('kn-svg');
const el=(t,a)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);M.appendChild(e);return e};
const rad=x=>x*Math.PI/180,km=(a,b)=>2*6371*Math.asin(Math.sqrt(Math.sin(rad(b[1]-a[1])/2)**2+Math.cos(rad(a[1]))*Math.cos(rad(b[1]))*Math.sin(rad(b[0]-a[0])/2)**2));
const D=T.map(a=>T.map(b=>km(a.q,b.q))),O=D.map((r,i)=>r.map((x,j)=>[x,j]).filter(x=>x[1]!==i).sort((a,b)=>a[0]-b[0]).map(x=>x[1])),[x0,y0,x1,y1]=C.boite;
el('path',{class:'di-pays',d:C.pays});const F=el('path',{class:'kn-fond'}),S=el('path',{class:'kn-sans'}),R=el('path',{class:'kn-rec'}),P=T.map((t,i)=>{const c=el('circle',{cx:t.x,cy:t.y});const u=document.createElementNS(NS,'title');u.textContent=t.n;c.appendChild(u);c.addEventListener('click',()=>{$('kn-dep').value=i;voir()});return c});
T.map((t,i)=>[t.n,i]).sort((a,b)=>a[0].localeCompare(b[0],'fr')).forEach(([t,i])=>$('kn-dep').add(new Option(t,i)));$('kn-dep').value=T.findIndex(t=>t.n==='Tamanrasset');
const seg=(i,j)=>`M${T[i].x} ${T[i].y}L${T[j].x} ${T[j].y}`;
function voir(){const k=+$('kn-k').value,d=+$('kn-dep').value,V=O.map(o=>o.slice(0,k)),nord=$('kn-zoom').value==='nord',u=nord?.55:1;$('kn-kv').textContent=k;
 M.setAttribute('viewBox',nord?`${x0+330} ${y0-14} ${x1-x0-420} 270`:`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
 const par=T.map((_,j)=>j).filter(j=>V[j].includes(d));let f='';V.forEach((v,i)=>v.forEach(j=>f+=seg(i,j)));F.setAttribute('d',f);
 S.setAttribute('d',V[d].filter(j=>!par.includes(j)).map(j=>seg(d,j)).join('')+par.filter(j=>!V[d].includes(j)).map(j=>seg(d,j)).join(''));R.setAttribute('d',V[d].filter(j=>par.includes(j)).map(j=>seg(d,j)).join(''));
 P.forEach((c,i)=>{const a=V[d].includes(i),b=par.includes(i);c.setAttribute('r',(i===d?8:a||b?6:3)*u);c.setAttribute('class',i===d?'di-src':a&&b?'di-w':a?'kn-a':b?'di-iso':'di-p')});
 const vu=new Set;let g=0;for(let i=0;i<n;i++)if(!vu.has(i)){g++;const p=[i];while(p.length){const j=p.pop();if(vu.has(j))continue;vu.add(j);p.push(...V[j],...T.map((_,m)=>m).filter(m=>V[m].includes(j)))}}
 const jam=T.filter((_,j)=>!V.some(v=>v.includes(j))).length;$('kn-texte').textContent=`${T[d].n} choisit ${V[d].map(j=>`${T[j].n} (${Math.round(D[d][j])} km)`).join(', ')}. ${par.length?'Elle est choisie par '+par.map(j=>T[j].n).join(', '):'Personne ne la choisit'}. Dans tout le pays : ${g} groupe${g>1?'s':''} et ${jam?jam+(jam>1?' wilayas jamais choisies':' wilaya jamais choisie'):'aucune wilaya oubliée'}.`}
['kn-k','kn-dep','kn-zoom'].forEach(i=>$(i).addEventListener('input',voir));voir();
})();
