// Atelier du chapitre 5 d'ECO2 : le plus court chemin entre deux chefs-lieux, et l'effet d'une route coupée.
(async function(){
const base=document.querySelector('script[src$="eco2-05.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i);
const [C,J]=await Promise.all(['carte.json','eco2-05.json'].map(async f=>(await fetch(new URL(f,base))).json())),M=$('rt-svg'),[x0,y0,x1,y1]=C.boite;
const el=(t,a)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);M.appendChild(e);return e};
const rad=x=>x*Math.PI/180,vol=(a,b)=>2*6371*Math.asin(Math.sqrt(Math.sin(rad(b[1]-a[1])/2)**2+Math.cos(rad(a[1]))*Math.cos(rad(b[1]))*Math.sin(rad(b[0]-a[0])/2)**2));
const V=[];J.e.forEach(([a,b,k],i)=>{(V[a]=V[a]||[]).push([b,k,i]);(V[b]=V[b]||[]).push([a,k,i])});
const coupe=new Set();let choix='rt-a',tr=[],premier=null;
function chemin(s,t){const d=[],p=[],f=[];d[s]=0;for(;;){let u=-1;for(const i in d)if(!f[i]&&(u<0||d[i]<d[u]))u=+i;if(u<0)return null;if(u===t)break;f[u]=1;for(const [v,k,e] of V[u])if(!coupe.has(e)&&!(d[v]<=d[u]+k)){d[v]=d[u]+k;p[v]=[u,e]}}
 const c=[],n=[t];for(let v=t;v!==s;v=p[v][0]){c.unshift(p[v][1]);n.unshift(p[v][0])}return{km:d[t],c,n}}
el('path',{class:'di-pays',d:C.pays});el('path',{class:'rt-fond',d:J.e.map(e=>e[3]).join('')});const L=el('path',{class:'rt-vol'}),S=el('path',{class:'kn-rec'}),X=el('path',{class:'rt-coupe'});
const P=J.n.map((n,i)=>{const c=el('circle',{cx:J.p[i][0],cy:J.p[i][1]});const t=document.createElementNS(NS,'title');t.textContent=n;c.appendChild(t);c.addEventListener('click',()=>{$(choix).value=i;choix=choix==='rt-a'?'rt-b':'rt-a';remise()});return c});
['rt-a','rt-b'].forEach((s,m)=>{J.n.map((n,i)=>[n,i]).sort((a,b)=>a[0].localeCompare(b[0],'fr')).forEach(([n,i])=>$(s).add(new Option(n,i)));$(s).value=J.n.indexOf(m?'Constantine':'Béjaïa');$(s).addEventListener('input',remise)});
const f=x=>Math.round(x).toLocaleString('fr-FR');
function remise(){coupe.clear();premier=null;voir()}
function voir(){const a=+$('rt-a').value,b=+$('rt-b').value,nord=$('rt-zoom').value==='nord',u=nord?.55:1;M.setAttribute('viewBox',nord?`${x0+330} ${y0-14} ${x1-x0-420} 270`:`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
 P.forEach((c,i)=>{const s=i===a||i===b;c.setAttribute('r',(s?8:3)*u);c.setAttribute('class',s?'di-src':'di-p')});
 const q=a===b?null:chemin(a,b);tr=q?q.c:[];L.setAttribute('d',a===b?'':`M${J.p[a]}L${J.p[b]}`);S.setAttribute('d',tr.map(i=>J.e[i][3]).join(''));X.setAttribute('d',[...coupe].map(i=>J.e[i][3]).join(''));$('rt-coupe').disabled=!q;$('rt-remet').disabled=!coupe.size;
 if(a===b){$('rt-texte').textContent='Choisissez deux villes différentes.';return}
 const v=vol(J.q[a],J.q[b]);if(!q){$('rt-texte').textContent=`${coupe.size} coupure${coupe.size>1?'s':''} : il n'y a plus aucune route entre ${J.n[a]} et ${J.n[b]}. Le poids tombe à zéro.`;return}
 if(!coupe.size)premier=q.km;const par=q.n.filter(i=>i<48&&i!==a&&i!==b).map(i=>J.n[i]);
 $('rt-texte').textContent=`${/^[AEIOUÉ]/.test(J.n[a])?"D'":'De '}${J.n[a]} à ${J.n[b]} : ${f(v)} km à vol d'oiseau, ${f(q.km)} km par la route, soit ${(q.km/v).toLocaleString('fr-FR',{maximumFractionDigits:2})} fois la ligne droite.`+(par.length?` Le chemin passe par ${par.join(', ')}.`:'')+(coupe.size?` Après ${coupe.size} coupure${coupe.size>1?'s':''}, le trajet s'allonge de ${f(q.km-premier)} km.`:'')}
$('rt-coupe').addEventListener('click',()=>{if(!tr.length)return;const m=tr.filter(i=>J.e[i][0]>=48&&J.e[i][1]>=48),t=m.length?m:tr;coupe.add(t.reduce((x,i)=>J.e[i][2]>J.e[x][2]?i:x));voir()});
$('rt-remet').addEventListener('click',remise);$('rt-zoom').addEventListener('input',voir);voir();
})();
