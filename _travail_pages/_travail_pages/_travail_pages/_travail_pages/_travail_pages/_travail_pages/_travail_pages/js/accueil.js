// Carte de l'accueil : réponse y = (I - rho W)^(-1) e_j, calculée par la série e + rho W e + rho² W² e + ...
(async function(){
const c=await (await fetch('js/carte.json')).json(),W=c.wilayas,n=W.length,NS='http://www.w3.org/2000/svg';
const $=i=>document.getElementById(i),svg=$('carte'),fr=(x,d)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d});
const el=(t,a,p)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);p.appendChild(e);return e};
el('rect',{class:'eau',x:-4000,y:-4000,width:8000,height:8000},svg);el('path',{class:'terres',d:c.terres},svg);
const P=W.map((w,i)=>{const p=el('path',{class:'w',d:w.d},svg);el('title',{},p).textContent=w.n;p.addEventListener('click',()=>{$('wil').value=i;maj()});return p});
el('path',{class:'pays',d:c.pays},svg);el('text',{class:'hydro',x:-190,y:-505,transform:'rotate(-7 -190 -505)'},svg).textContent='Mer Méditerranée';
const sel=$('wil');W.map((w,i)=>[w.n,i]).sort((a,b)=>a[0].localeCompare(b[0],'fr')).forEach(([t,i])=>sel.add(new Option(t,i)));
sel.value=W.findIndex(w=>w.c==='06');
const S=[.001,.01,.05,.2],L=['moins de 0,001','0,001 à 0,01','0,01 à 0,05','0,05 à 0,2','0,2 et plus'];
$('legende').innerHTML='<li><i style="background:var(--choc)"></i>origine</li>'+L.map((t,k)=>`<li><i style="background:var(--c${k})"></i>${t}</li>`).join('');
const pas=x=>W.map(w=>w.v.reduce((s,j)=>s+x[j],0)/w.v.length);
function reponse(j,r,tours){let t=W.map((_,i)=>+(i===j)),y=t.slice();for(let k=0;k<tours;k++){t=pas(t).map(v=>v*r);y=y.map((v,i)=>v+t[i]);if(Math.max(...t)<1e-13)break}return y}
function peindre(y,j){y.forEach((v,i)=>{const k=S.filter(s=>v>=s).length;P[i].setAttribute('class','w k'+k+(i===j?' src':''));P[i].firstChild.textContent=W[i].n+' : '+fr(v,3)})}
let min=null,tour=0;const calme=matchMedia('(prefers-reduced-motion:reduce)').matches;
function texte(y,j,av){const a=y.reduce((s,v)=>s+v,0)-y[j],o=y.map((v,i)=>[v,i]).filter(x=>x[1]!==j).sort((p,q)=>q[0]-p[0]);
 $('lecture').textContent=(av||'')+`L'effet vaut ${fr(y[j],3)} à ${W[j].n} et ${fr(a,3)} au total dans les 47 autres wilayas.`+(a>0?` Le plus touché des voisins : ${W[o[0][1]].n} (${fr(o[0][0],3)}).`:'')}
function maj(){clearInterval(min);min=null;tour=0;const j=+sel.value,r=+$('rho').value;$('rhov').textContent=fr(r,2);const y=reponse(j,r,900);peindre(y,j);texte(y,j)}
function avance(){const j=+sel.value,r=+$('rho').value,y=reponse(j,r,tour);peindre(y,j);
 texte(y,j,tour?`Après ${tour} tour${tour>1?'s':''} : `:'Au départ : ');if(++tour>12){clearInterval(min);maj()}}
$('jouer').addEventListener('click',()=>{if(calme){avance();return}clearInterval(min);tour=0;avance();min=setInterval(avance,650)});
sel.addEventListener('change',maj);$('rho').addEventListener('input',maj);
const [x0,y0,x1,y1]=c.boite;
function cadre(){const large=innerWidth>=992,b=$('hero').getBoundingClientRect();
 if(large){const h=(y1-y0)+90,s=b.height/h,w=b.width/s;svg.setAttribute('viewBox',`${x1+Math.max(30,(b.width-1240)/2/s)-w} ${y0-62} ${w} ${h}`);svg.setAttribute('preserveAspectRatio','xMaxYMid slice')}
 else{svg.setAttribute('viewBox',`${x0-25} ${y0-70} ${x1-x0+50} ${y1-y0+95}`);svg.removeAttribute('preserveAspectRatio')}}
addEventListener('resize',cadre);cadre();maj();
})();
