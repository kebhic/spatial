// Atelier du chapitre 6 d'ECO2 : l'effet total d'un choc selon la normalisation de la contiguïté.
(async function(){
const base=document.querySelector('script[src$="eco2-06.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),C=await (await fetch(new URL('carte.json',base))).json(),L=C.wilayas,n=L.length,M=$('no-svg'),[x0,y0,x1,y1]=C.boite;
let v=L.map(()=>1),m=1;for(let k=0;k<2000;k++){const u=L.map((w,i)=>v[i]+w.v.reduce((s,j)=>s+v[j],0));m=Math.max(...u);v=u.map(x=>x/m)}
const DIV={ligne:L.map(w=>w.v.length),rayon:L.map(()=>m-1),max:L.map(()=>Math.max(...L.map(w=>w.v.length)))},NOM={ligne:'Par ligne',rayon:'Par le rayon spectral',max:'Par le plus grand nombre de voisines'};
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const P=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);const t=document.createElementNS(NS,'title');e.appendChild(t);e.addEventListener('click',()=>{$('no-src').value=i;voir()});M.appendChild(e);return e});
L.map((w,i)=>[w.n,i]).sort((a,b)=>a[0].localeCompare(b[0],'fr')).forEach(([t,i])=>$('no-src').add(new Option(t,i)));
const f=(x,d=2)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d});
function voir(){const r=+$('no-rho').value/100,s=$('no-src').value,q=$('no-type').value,D=DIV[q],x=L.map((_,i)=>s==='tous'||+s===i?1:0);$('no-rv').textContent=f(r);
 let e=x.slice();for(let k=0;k<600;k++)e=L.map((w,i)=>x[i]+r*w.v.reduce((a,j)=>a+e[j],0)/D[i]);
 const tous=s==='tous',B=tous?[1.4,1.7,2,2.3]:[.01,.03,.1,.3],g=y=>B.filter(b=>y>=b-1e-6).length;
 P.forEach((p,i)=>{p.setAttribute('class','no-c'+g(e[i])+(+s===i&&!tous?' no-src':''));p.firstChild.textContent=`${L[i].n} : ${f(e[i],3)}`});
 ['moins de '+f(B[0]),...[0,1,2].map(i=>`${f(B[i])} à ${f(B[i+1])}`),f(B[3])+' et plus'].forEach((t,i)=>$('no-l'+i).textContent=t);
 const o=e.map((y,i)=>[y,i]).sort((a,b)=>b[0]-a[0]),som=e.reduce((a,b)=>a+b,0);
 $('no-texte').textContent=tous?(o[0][0]-o[n-1][0]<1e-6?`${NOM[q]} : chaque wilaya reçoit exactement ${f(o[0][0])}. La carte ne compte plus.`:`${NOM[q]} : de ${f(o[n-1][0])} (${L[o[n-1][1]].n}) à ${f(o[0][0])} (${L[o[0][1]].n}). Une wilaya bien entourée amplifie davantage.`)
 :`${NOM[q]} : un choc de 1 à ${L[s].n} donne ${f(e[s])} sur place et ${f(som)} en tout.`+(r?` Ensuite viennent ${o.filter(z=>z[1]!==+s).slice(0,3).map(z=>`${L[z[1]].n} (${f(z[0],3)})`).join(', ')}.`:' Rien ne se propage.')}
['no-type','no-src','no-rho'].forEach(i=>$(i).addEventListener('input',voir));voir();
})();
