// Atelier du chapitre 5 d'ECO3 : jusqu'où va un choc, selon le SMA et le SEM.
(async function(){
const base=document.querySelector('script[src$="eco3-05.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco3-05.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('mm-svg'),S=$('mm-w'),[x0,y0,x1,y1]=C.boite,B=[1,5,10,20];
const f=(x,d=0)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d});M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const Q=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;trace()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Djelfa');
function trace(){const s=+S.value,l=+$('mm-l').value,m=$('mm-m').value;$('mm-o').value=f(l,2);let v=Array(n).fill(0);v[s]=100;let o=[...v];for(let t=0;t<(m==='SMA'?1:400);t++){v=D.v.map(q=>l*q.reduce((a,j)=>a+v[j],0)/q.length);o=o.map((q,i)=>q+v[i])}
Q.forEach((e,i)=>{e.setAttribute('class','w k'+B.filter(q=>o[i]>=q).length+(i===s?' pm-sel':''));e.firstChild.textContent=`${L[i].n} : ${f(o[i],1)}`});M.appendChild(Q[s]);
const r=o.reduce((a,q)=>a+q,0)-o[s],nb=o.filter((q,i)=>i!==s&&q>=1).length;$('mm-texte').textContent=l?`${m}, choc de 100 à ${L[s].n} : ${f(o[s])} chez elle, ${f(r)} en tout ailleurs. Autres wilayas qui reçoivent 1 ou plus : ${nb}. ${m==='SMA'?`Le choc s’arrête à ses ${D.v[s].length} voisines.`:'Le choc atteint toutes les wilayas, même très peu.'}`:`Avec λ = 0, le choc reste à ${L[s].n}. Les deux modèles sont identiques.`}
for(const e of[S,$('mm-m'),$('mm-l')])e.addEventListener('input',trace);trace();
})();
