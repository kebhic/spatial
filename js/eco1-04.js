// Atelier du chapitre 4 d'ECO1 : la régression entre deux communes qui s'influencent.
(function(){
const NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),M=$('si-svg'),f=x=>x.toLocaleString('fr-FR',{minimumFractionDigits:2,maximumFractionDigits:2}).replace('-','−'),normal=()=>Math.sqrt(-2*Math.log(1-Math.random()))*Math.cos(2*Math.PI*Math.random());
const el=(t,a,x)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);if(x)e.textContent=x;M.appendChild(e);return e};let E=[];
function tire(){E=Array.from({length:+$('si-n').value},()=>[normal(),normal()]);trace()}
function trace(){const r=+$('si-rho').value,d=1-r*r,P=E.map(([a,b])=>[(b+r*a)/d,(a+r*b)/d]);let xy=0,xx=0;for(const[x,y]of P){xy+=x*y;xx+=x*x}const p=xy/xx,s=3.2*Math.sqrt(1+r*r)/d,X=v=>260+v/s*200,Y=v=>190-v/s*170;
M.replaceChildren();el('path',{d:'M50 190H470M260 15V365',class:'si-axe'});el('text',{x:470,y:210,'text-anchor':'end',class:'si-t'},'commune B');el('text',{x:268,y:26,class:'si-t'},'commune A');
for(const[x,y]of P.slice(0,400))if(Math.abs(x)<s&&Math.abs(y)<s)el('circle',{cx:X(x).toFixed(1),cy:Y(y).toFixed(1),r:3,class:'si-p'});
for(const[q,c]of[[r,'si-v'],[p,'si-m']])el('path',{d:`M${X(-s)} ${Y(-q*s)}L${X(s)} ${Y(q*s)}`,class:c});
$('si-out').value=f(r);$('si-texte').textContent=`Vraie influence : ${f(r)}. La régression trouve ${f(p)}. Avec une infinité de paires, elle trouverait ${f(2*r/(1+r*r))}. `+(Math.abs(r)<.01?'Sans influence, il n’y a pas de simultanéité.':'')}
$('si-rho').addEventListener('input',trace);$('si-n').addEventListener('input',tire);$('si-neuf').addEventListener('click',tire);tire();
})();
