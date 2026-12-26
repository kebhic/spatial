// Atelier du chapitre 5 d'ECO1 : les pentes trouvées quand on oublie un canal.
(async function(){
const base=document.querySelector('script[src$="eco1-05.js"]').src,$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco1-05.json'].map(async f=>(await fetch(new URL(f,base))).json())),V=C.wilayas.map(w=>w.v),n=V.length,f=(x,d=2)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−');
const moy=e=>V.map(v=>v.reduce((s,j)=>s+e[j],0)/v.length),normal=()=>Math.sqrt(-2*Math.log(1-Math.random()))*Math.cos(2*Math.PI*Math.random());
function inverse(r){const M=[];for(let j=0;j<n;j++){let v=Array.from({length:n},(_,i)=>i===j?1:0),t=v.slice();for(let k=0;k<200&&r>0;k++){v=moy(v).map(q=>r*q);t=t.map((q,i)=>q+v[i])}M.push(t)}return M}
const fois=(M,e)=>{const o=new Array(n).fill(0);for(let j=0;j<n;j++){const a=e[j],c=M[j];for(let i=0;i<n;i++)o[i]+=c[i]*a}return o};
function trace(){const c=$('ob-can').value,x=D[$('ob-var').value],r=+$('ob-int').value,M=(c==='y'||c==='e')?inverse(r):null,wx=moy(x),B=[];$('ob-out').value=f(r);let faux=0,s1=0,s2=0,se=0;
for(let k=0;k<1000;k++){const e=Array.from({length:n},normal);let y;if(c==='y')y=fois(M,x.map((v,i)=>v+e[i]));else if(c==='e'){const u=fois(M,e);y=x.map((v,i)=>v+u[i])}else y=x.map((v,i)=>v+(c==='x'?r*wx[i]:0)+e[i]);
const m=y.reduce((a,b)=>a+b,0)/n,b=y.reduce((a,v,i)=>a+v*x[i],0)/n,q=y.reduce((a,v,i)=>a+(v-m-b*x[i])**2,0),s=Math.sqrt(q/(n-2)/n),z=Math.abs(b-1)>2.013*s;B.push([b,z]);if(z)faux++;s1+=b;s2+=b*b;se+=s}
const mb=s1/1000,sd=Math.sqrt(s2/1000-mb*mb),lo=0,hi=2.4,K=48,H=Array.from({length:K},()=>[0,0]);for(const[b,z]of B){const i=Math.floor((b-lo)/(hi-lo)*K);if(i>=0&&i<K)H[i][z?1:0]++}
const X=v=>30+(v-lo)/(hi-lo)*500,h=Math.max(...H.map(a=>a[0]+a[1])),u=210/h,w=500/K;let o='';H.forEach((a,i)=>{const q=X(lo+i*(hi-lo)/K)+.7;o+=`<rect x="${q}" y="${250-a[0]*u}" width="${w-1.4}" height="${a[0]*u}" class="ob-ok"/><rect x="${q}" y="${250-(a[0]+a[1])*u}" width="${w-1.4}" height="${a[1]*u}" class="ob-non"/>`});
for(const v of[0,.5,1,1.5,2])o+=`<text class="si-t" x="${X(v)}" y="276" text-anchor="middle">${f(v,1)}</text>`;$('ob-svg').innerHTML=o+`<path class="si-axe" d="M30 250H530"/><path class="ob-vrai" d="M${X(1)} 26V250"/><text class="si-t" x="${X(1)}" y="18" text-anchor="middle">vraie valeur : 1</text>`;
$('ob-texte').textContent=`Pente moyenne : ${f(mb)}. Dispersion réelle : ${f(sd)} ; écart-type affiché : ${f(se/1000)}. La vraie valeur est rejetée ${f(faux/10,1)} fois sur 100, au lieu de 5.`}
for(const i of['ob-can','ob-var','ob-int'])$(i).addEventListener('input',trace);$('ob-can').value='x';trace();
})();
