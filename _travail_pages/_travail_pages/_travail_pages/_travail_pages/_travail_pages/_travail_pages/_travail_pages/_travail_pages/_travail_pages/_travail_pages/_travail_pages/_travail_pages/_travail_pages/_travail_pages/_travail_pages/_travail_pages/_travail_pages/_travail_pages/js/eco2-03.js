// Atelier du chapitre 3 d'ECO2 : seuil ou distance inverse entre les 48 chefs-lieux.
(async function(){
const base=document.querySelector('script[src$="eco2-03.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i);
const [C,T]=await Promise.all(['carte.json','eco2-03.json'].map(async f=>(await fetch(new URL(f,base))).json())),n=T.length,M=$('di-svg');
const el=(t,a,p)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);(p||M).appendChild(e);return e},fr=(x,d)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d});
const rad=x=>x*Math.PI/180,km=(a,b)=>2*6371*Math.asin(Math.sqrt(Math.sin(rad(b[1]-a[1])/2)**2+Math.cos(rad(a[1]))*Math.cos(rad(b[1]))*Math.sin(rad(b[0]-a[0])/2)**2));
const D=T.map(a=>T.map(b=>km(a.q,b.q))),[x0,y0,x1,y1]=C.boite;
el('path',{class:'di-pays',d:C.pays});const L=el('path',{class:'di-l'}),K=T.map((t,i)=>{const c=el('circle',{cx:t.x,cy:t.y});el('title',{},c);c.addEventListener('click',()=>{$('di-dep').value=i;voir()});return c});
T.map((t,i)=>[t.n,i]).sort((a,b)=>a[0].localeCompare(b[0],'fr')).forEach(([t,i])=>$('di-dep').add(new Option(t,i)));$('di-dep').value=T.findIndex(t=>t.n==='Béjaïa');
function voir(){
 const seuil=$('di-mode').value==='seuil',d=+$('di-dep').value,s=+$('di-s').value,a=+$('di-a').value;
 $('di-bs').hidden=!seuil;$('di-ba').hidden=seuil;$('di-sv').textContent=s+' km';$('di-av').textContent=fr(a,1);
 M.setAttribute('viewBox',$('di-zoom').value==='nord'?`${x0+330} ${y0-14} ${x1-x0-420} 270`:`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
 const u=$('di-zoom').value==='nord'?.55:1;let w,txt;
 if(seuil){const v=T.map((_,i)=>D[i].filter((x,j)=>j!==i&&x<=s).length);let p='';for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(D[i][j]<=s)p+=`M${T[i].x} ${T[i].y}L${T[j].x} ${T[j].y}`;
  L.setAttribute('d',p);L.setAttribute('class','di-l');const m=v.reduce((x,y)=>x+y,0),iso=v.filter(x=>!x).length;
  w=T.map((_,j)=>j!==d&&D[d][j]<=s?1/v[d]:0);
  K.forEach((c,i)=>{c.setAttribute('r',(v[i]?5:8)*u);c.setAttribute('class',i===d?'di-src':v[i]?'di-p':'di-iso')});
  const vs=T.map((t,j)=>[D[d][j],t.n,j]).filter(x=>x[2]!==d&&x[0]<=s).sort((x,y)=>x[0]-y[0]);
  txt=`${m/2} liens, ${fr(m/n,2)} voisines en moyenne, ${iso?iso+(iso>1?' wilayas isolées':' wilaya isolée'):'aucune wilaya isolée'}. ${T[d].n} : `+(vs.length?`${vs.length} voisine${vs.length>1?'s':''}, poids 1/${vs.length} chacune${vs.length>5?', de '+vs[0][1]+' à '+vs[vs.length-1][1]:' ('+vs.map(x=>x[1]).join(', ')+')'}.`:'aucune voisine, sa ligne ne peut pas être normalisée.')}
 else{const b=D[d].map((x,j)=>j===d?0:x**-a),S=b.reduce((x,y)=>x+y,0);w=b.map(x=>x/S);const o=w.map((x,j)=>[x,j]).sort((x,y)=>y[0]-x[0]),e=1/w.reduce((x,y)=>x+y*y,0);
  L.setAttribute('d',o.slice(0,47).filter(x=>x[0]>=.01).map(([,j])=>`M${T[d].x} ${T[d].y}L${T[j].x} ${T[j].y}`).join(''));L.setAttribute('class','di-l un');
  K.forEach((c,i)=>{c.setAttribute('r',i===d?6*u:Math.max(2.4,34*Math.sqrt(w[i]))*u);c.setAttribute('class',i===d?'di-src':'di-w')});
  txt=`Depuis ${T[d].n}, les plus lourdes : ${o.slice(0,3).map(([x,j])=>`${T[j].n} ${fr(x,3)} (${Math.round(D[d][j])} km)`).join(', ')}. C'est comme avoir ${fr(e,1)} voisines de même poids.`}
 K.forEach((c,i)=>c.firstChild.textContent=T[i].n+(i===d?'':` : ${Math.round(D[d][i])} km, poids ${fr(w[i],3)}`));$('di-texte').textContent=txt}
['di-mode','di-dep','di-s','di-a','di-zoom'].forEach(i=>$(i).addEventListener('input',voir));voir();
})();
