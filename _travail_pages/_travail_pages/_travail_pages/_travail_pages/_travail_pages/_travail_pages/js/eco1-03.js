// Atelier du chapitre 3 d'ECO1 : jusqu'où va un choc, selon le canal.
(async function(){
const base=document.querySelector('script[src$="eco1-03.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),C=await(await fetch(new URL('carte.json',base))).json(),L=C.wilayas,M=$('ca-svg'),[x0,y0,x1,y1]=C.boite,S=$('ca-wil');
const f=(x,d=1)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}),B=[.1,1,5,15];
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const P=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;trace()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Djelfa');
const moy=e=>L.map(w=>w.v.reduce((s,j)=>s+e[j],0)/w.v.length);
function trace(){const k=+S.value,c=$('ca-canal').value,z=$('ca-choc').value,r=+$('ca-int').value,a=L.map((_,i)=>i===k?100:0);let e=a.slice();
if(c==='y'||(c==='e'&&z==='e')){let v=a;for(let t=0;t<250;t++){v=moy(v).map(q=>r*q);e=e.map((q,i)=>q+v[i])}}else if(c==='x'&&z==='x')e=moy(a).map((q,i)=>a[i]+r*q);
P.forEach((p,i)=>{p.setAttribute('class','w'+(i===k?' src':' k'+B.filter(b=>e[i]>=b).length));p.firstChild.textContent=`${L[i].n} : ${f(e[i],2)}`});$('ca-out').value=f(r,2);
const V=L[k].v,o=e.reduce((s,q,i)=>i===k?s:s+q,0),n=e.filter((q,i)=>i!==k&&q>=.1).length,lo=e.reduce((s,q,i)=>i===k||V.includes(i)?s:s+q,0);
$('ca-texte').textContent=`${L[k].n} reçoit ${f(e[k])}. `+(o<1e-9?'Aucune autre wilaya ne reçoit rien'+(r===0?' : l’intensité est nulle.':c==='x'?' : le canal X ne transmet pas l’imprévu.':' : le canal erreurs ne transmet pas les variables observées.'):`Ses ${V.length} voisines reçoivent ensemble ${f(o-lo)}, et les autres wilayas ${f(lo)}. L’effet dépasse 0,1 dans ${n} wilaya${n>1?'s':''} en plus d’elle.`)}
for(const i of['ca-canal','ca-choc','ca-wil','ca-int'])$(i).addEventListener('input',trace);trace();
})();
