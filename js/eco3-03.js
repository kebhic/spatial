// Atelier du chapitre 3 d'ECO3 : une vague dans le modèle SAR.
(async function(){
const base=document.querySelector('script[src$="eco3-03.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco3-03.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('sr-svg'),S=$('sr-w'),K=$('sr-k'),R=$('sr-r'),[x0,y0,x1,y1]=C.boite,B=[.01,.1,.5,2],b=-D.sar[1]/10;
const f=(x,d=2)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−');M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const Q=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;stop();trace()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Bouira');
const pas=(v,r)=>D.v.map(l=>r*l.reduce((s,j)=>s+v[j],0)/l.length),pc=v=>100*(Math.exp(v)-1);
function trace(){const s=+S.value,k=+K.value,r=+R.value;$('sr-out').value=k;$('sr-ro').value=f(r);let v=Array(n).fill(0);v[s]=b;let o=[...v];for(let t=0;t<k;t++){v=pas(v,r);o=o.map((q,i)=>q+v[i])}const p=o.map(pc),nb=p.filter((q,i)=>i!==s&&q>=.01).length,re=100*(o[s]/b-1),fini=100*o.reduce((a,q)=>a+q,0);
Q.forEach((e,i)=>{e.setAttribute('class','w k'+B.filter(q=>p[i]>=q).length+(i===s?' pm-sel':''));e.firstChild.textContent=`${L[i].n} : +${f(p[i],3)} %`});M.appendChild(Q[s]);
$('sr-texte').textContent=`Après ${k} vague${k>1?'s':''} : ${L[s].n} +${f(p[s])} % d’emploi industriel. Les retours ont augmenté l’effet de départ de ${f(re,1)} %. Autres wilayas touchées (0,01 % ou plus) : ${nb}. Effet total si tout le pays changeait, une fois la vague finie : +${f(pc(b/(1-r)),1)} %.`}
let j=0;const stop=()=>{clearInterval(j);j=0;$('sr-jouer').textContent='Lancer la vague'};$('sr-jouer').addEventListener('click',()=>{if(j)return stop();K.value=0;trace();$('sr-jouer').textContent='Arrêter';j=setInterval(()=>{if(+K.value>=10)return stop();K.value=+K.value+1;trace()},900)});$('sr-est').addEventListener('click',()=>{R.value=.52;trace()});
K.addEventListener('input',()=>{stop();trace()});for(const e of[S,R])e.addEventListener('input',trace);trace();
})();
