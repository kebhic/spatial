// Atelier du chapitre 2 d'ECO1 : zones différentes, ou voisines qui s'influencent ?
(async function(){
const base=document.querySelector('script[src$="eco1-02.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,J]=await Promise.all(['carte.json','eco1-02.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('dh-svg'),[x0,y0,x1,y1]=C.boite;
const V=L.map(w=>w.v),B=[-1.2,-.4,.4,1.2],f=x=>x.toLocaleString('fr-FR',{minimumFractionDigits:3,maximumFractionDigits:3}).replace('-','−'),N=['Nord','Hauts Plateaux','Sud'];
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);const P=L.map(w=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));M.appendChild(e);return e});
const moy=t=>t.reduce((a,b)=>a+b,0)/t.length,centre=y=>{const m=moy(y);return y.map(v=>v-m)},zones=y=>{const m=[0,1,2].map(k=>moy(y.filter((_,i)=>J.z[i]===k)));return y.map((v,i)=>v-m[J.z[i]])};
const moran=e=>{let a=0,b=0;e.forEach((x,i)=>{b+=x*x;a+=x*V[i].reduce((s,j)=>s+e[j],0)/V[i].length});return a/b},normal=()=>Math.sqrt(-2*Math.log(1-Math.random()))*Math.cos(2*Math.PI*Math.random());
let y=J.y,sans=false,secret=null,repondu=false,bons=0,total=0,fin='';
function neuve(){const e=L.map(normal);if(Math.random()<.5){secret='a';const k=Math.floor(Math.random()*3);return e.map((v,i)=>v+(J.z[i]===k?1.4:-.6))}secret='b';let q=e.slice();for(let t=0;t<80;t++)q=e.map((v,i)=>v+.7*V[i].reduce((s,j)=>s+q[j],0)/V[i].length);return q}
function dessine(){const t=centre(y),e=sans?zones(y):t,s=Math.sqrt(moy(t.map(v=>v*v)));P.forEach((p,i)=>{const v=e[i]/s;p.setAttribute('class','re-c'+B.filter(b=>v>=b).length);p.firstChild.textContent=`${L[i].n} (${N[J.z[i]]})`});
$('dh-zone').setAttribute('aria-pressed',sans);$('dh-zone').textContent=sans?'Remettre les moyennes de zone':'Retirer les moyennes de zone';$('dh-choix').hidden=!secret||repondu;
$('dh-texte').textContent=(secret?'Carte mystère. ':"Vraie carte de l'analphabétisme en 2008. ")+`Indice de Moran : ${f(moran(t))}`+(sans?`. Après retrait des zones : ${f(moran(e))}. `:'. ')+(fin||(secret?'Zones différentes, ou voisines qui s’influencent ?':sans?'Il reste un regroupement : les zones ne suffisent pas.':''))}
function repond(c){repondu=true;total++;const ok=c===secret;if(ok)bons++;sans=true;fin=(ok?'Bien vu : ':'Raté : ')+(secret==='a'?'les zones diffèrent, et personne n’influence personne.':'les voisines s’influencent, et les zones ne comptent pas.')+` Score : ${bons} sur ${total}.`;dessine()}
$('dh-vrai').addEventListener('click',()=>{y=J.y;secret=null;sans=false;fin='';dessine()});$('dh-neuf').addEventListener('click',()=>{y=neuve();sans=false;repondu=false;fin='';dessine()});$('dh-zone').addEventListener('click',()=>{sans=!sans;dessine()});$('dh-a').addEventListener('click',()=>repond('a'));$('dh-b').addEventListener('click',()=>repond('b'));dessine();
})();
