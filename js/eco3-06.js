// Atelier du chapitre 6 d'ECO3 : les deux canaux du SDM, avec beta = 1.
(async function(){
const base=document.querySelector('script[src$="eco3-06.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco3-06.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('ms-svg'),S=$('ms-w'),R=$('ms-r'),H=$('ms-t'),[x0,y0,x1,y1]=C.boite,B=[.01,.05,.15,.5];
const f=(x,d=2)=>(Math.abs(x)<.5*10**-d?0:x).toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−');M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const Q=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;trace()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Bouira');
const W=v=>D.v.map(q=>q.reduce((a,j)=>a+v[j],0)/q.length);
function effet(s,r,t){let u=Array(n).fill(0);u[s]=1;const w=W(u);let v=u.map((q,i)=>q+t*w[i]),o=[...v];for(let k=0;k<400;k++){v=W(v).map(q=>r*q);o=o.map((q,i)=>q+v[i]);if(Math.max(...v.map(Math.abs))<1e-6)break}return o}
function trace(){const s=+S.value,r=+R.value,t=+H.value;$('ms-ro').value=f(r);$('ms-to').value=f(t);const E=L.map((_,j)=>effet(j,r,t)),o=E[s],dir=E.reduce((a,e,j)=>a+e[j],0)/n,tot=(1+t)/(1-r);
Q.forEach((e,i)=>{e.setAttribute('class','w '+(o[i]<=-.01?'ms-n':'k'+B.filter(q=>o[i]>=q).length)+(i===s?' pm-sel':''));e.firstChild.textContent=`${L[i].n} : ${f(o[i],3)}`});M.appendChild(Q[s]);
const m=Math.abs(t+r)<1e-9?(r?'C’est un SEM : θ annule exactement la vague de ρ.':'Aucun canal n’est ouvert.'):!r?'C’est un SLX : l’effet s’arrête aux voisines.':!t?'C’est un SAR : seule la vague de ρ voyage.':'C’est un SDM : les deux canaux sont ouverts.';
$('ms-texte').textContent=`${L[s].n} garde ${f(o[s])}, et envoie ${f(o.reduce((a,q)=>a+q,0)-o[s])} aux autres. En moyenne dans le pays : direct ${f(dir)}, indirect ${f(tot-dir)}, total ${f(tot)}. ${m}`}
$('ms-nul').addEventListener('click',()=>{H.value=-R.value;trace()});$('ms-sar').addEventListener('click',()=>{H.value=0;trace()});$('ms-slx').addEventListener('click',()=>{R.value=0;trace()});for(const e of[S,R,H])e.addEventListener('input',trace);trace();
})();
