// Atelier du chapitre 1 d'ECO1 : les résidus sur la carte, et ce que donnerait le hasard.
(async function(){
const base=document.querySelector('script[src$="eco1-01.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,J]=await Promise.all(['carte.json','eco1-01.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('re-svg'),[x0,y0,x1,y1]=C.boite;
const V=L.map(w=>w.v),B=[-5,-2,2,5],f=(x,d=2)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−');
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);const P=L.map(w=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));M.appendChild(e);return e});
const moran=e=>{let a=0,b=0;e.forEach((x,i)=>{b+=x*x;a+=x*V[i].reduce((s,j)=>s+e[j],0)/V[i].length});return a/b},melange=e=>{const t=e.slice();for(let i=n-1;i>0;i--){const j=Math.floor(Math.random()*(i+1));[t[i],t[j]]=[t[j],t[i]]}return t};
let vus=0,plus=0;const carte=e=>P.forEach((p,i)=>{p.setAttribute('class','re-c'+B.filter(b=>e[i]>=b).length);p.firstChild.textContent=`${L[i].n} : ${f(e[i],1)}`});
function reel(){vus=plus=0;const m=J[+$('re-mod').value],i=m.e.map((x,k)=>[x,k]).sort((a,b)=>b[0]-a[0]);carte(m.e);$('re-texte').textContent=`Vraie carte. R² = ${f(m.r2)}. Indice de Moran des résidus : ${f(moran(m.e),3)}. Le modèle prévoit trop peu à ${L[i[0][1]].n} (${f(i[0][0],1)} points d'écart) et trop à ${L[i[n-1][1]].n} (${f(i[n-1][0],1)}).`}
function hasard(k){const m=J[+$('re-mod').value],I=moran(m.e);let e;for(let q=0;q<k;q++){e=melange(m.e);vus++;if(moran(e)>=I)plus++}carte(e);$('re-texte').textContent=`Carte mélangée au hasard. Moran : ${f(moran(e),3)}, contre ${f(I,3)} pour la vraie carte. En ${vus.toLocaleString('fr-FR')} mélange${vus>1?'s':''}, le hasard a fait aussi bien ${plus} fois.`}
$('re-mod').addEventListener('input',reel);$('re-vrai').addEventListener('click',reel);$('re-un').addEventListener('click',()=>hasard(1));$('re-mille').addEventListener('click',()=>hasard(1000));reel();
})();
