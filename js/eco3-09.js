// Atelier du chapitre 9 d'ECO3 : les trois interrupteurs du GNS.
(async function(){
const base=document.querySelector('script[src$="eco3-09.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco3-09.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,M=$('gx-svg'),[x0,y0,x1,y1]=C.boite,B=[.75,.9,1.11,1.33];
const f=(x,d=2)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−');M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const Q=L.map(w=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));M.appendChild(e);return e});
function trace(){const S=D[$('gx-y').value],k=['r','t','l'].map(i=>+$('gx-'+i).checked).join(''),m=S.m[k];
Q.forEach((e,i)=>{const v=m.p[i]/S.y[i];e.setAttribute('class','w mt'+B.filter(q=>v>=q).length);e.firstChild.textContent=`${L[i].n} : vraie valeur ${f(S.y[i],1)}, prévision ${f(m.p[i],1)}`});
const A=Object.entries(S.m).sort((a,b)=>a[1].aicc-b[1].aicc),b=A[0][1].aicc,X=v=>110+(v-b)*17;$('gx-axe').innerHTML='<text class="si-t" x="110" y="16">Écart d’AIC corrigé avec le meilleur</text>'+A.map(([c,q],i)=>`<text class="si-t" x="100" y="${46+i*32}" text-anchor="end"${c===k?' font-weight="700"':''}>${q.n}</text><rect x="110" y="${32+i*32}" width="${Math.max(3,X(q.aicc)-110)}" height="20" class="${c===k?'mt4':'mt1'}" stroke="var(--limite)"/><text class="si-t" x="${Math.max(113,X(q.aicc))+8}" y="${46+i*32}">${f(q.aicc-b,1)}</text>`).join('');
const p=[];if(k[0]==='1')p.push(`ρ = ${f(m.r)}`);if(k[1]==='1')p.push(`θ = ${f(m.t)}`);if(k[2]==='1')p.push(`λ = ${f(m.l)}`);const r=1+A.findIndex(q=>q[0]===k);
$('gx-texte').textContent=`${m.n}, ${m.k} paramètres${p.length?` (${p.join(', ')})`:''}. Rang selon l’AIC corrigé : ${r} sur 8, poids ${m.w} %. Erreur typique sur une wilaya cachée : ${f(m.eqm,0)} %. Effet total de l’analphabétisme : ${f(m.e[2])}${m.zT[0]!==m.zT[1]?`, entre ${f(m.zT[0])} et ${f(m.zT[1])} quand on déplace la dépendance`:''}.`}
for(const e of['y','r','t','l'])$('gx-'+e).addEventListener('input',trace);trace();
})();
