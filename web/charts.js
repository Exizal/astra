// Canvas scatter plots keep every supplied sample available to pan and zoom.
function plot(id, xs, ys, {xlabel='Time · BTJD (days)',ylabel='Relative flux',line=false,model=null}={}) {
  const host=document.getElementById(id);
  if(!host || !xs.length) return;
  host.innerHTML='<div class="chart"><canvas tabindex="0" aria-label="Interactive chart"></canvas><span class="tip"></span></div><div class="charttools">Wheel to zoom · drag to pan <button type="button">Reset view</button></div>';
  const canvas=host.querySelector('canvas'),tip=host.querySelector('.tip');
  const pts=xs.map((x,i)=>[x,ys[i]]).filter(p=>p.every(Number.isFinite));
  if(!pts.length) {host.textContent='No finite measurements.';return;}
  let lo=Infinity,hi=-Infinity;
  for(const [x] of pts){lo=Math.min(lo,x);hi=Math.max(hi,x);}
  const full=[lo,hi],left=63,right=12,top=20,bottom=36;
  let geom=null,drag=null;
  const num=x=>Number(x.toPrecision(6)).toString();
  const draw=()=>{
    if(!canvas.isConnected)return;
    let w=canvas.clientWidth,h=canvas.clientHeight;
    if(w<85 || h<40)return;
    const scale=window.devicePixelRatio||1;
    canvas.width=w*scale;canvas.height=h*scale;
    const c=canvas.getContext('2d');c.scale(scale,scale);
    const s=getComputedStyle(document.documentElement),color=k=>s.getPropertyValue(k);
    let ymin=Infinity,ymax=-Infinity;
    for(const [x,y] of pts)if(x>=lo&&x<=hi){ymin=Math.min(ymin,y);ymax=Math.max(ymax,y);}
    if(!isFinite(ymin)){return;}const pad=(ymax-ymin)*.08||1e-6;ymin-=pad;ymax+=pad;
    const dx=w-left-right,dy=h-top-bottom,X=x=>left+(x-lo)/(hi-lo||1)*dx,Y=y=>top+(ymax-y)/(ymax-ymin)*dy;
    geom={dx,X,Y};
    c.font='10px Segoe UI';c.fillStyle=color('--muted');c.strokeStyle=color('--line');c.lineWidth=.7;
    for(let j=0;j<=3;j++){const y=ymin+(ymax-ymin)*j/3;c.beginPath();c.moveTo(left,Y(y));c.lineTo(w-right,Y(y));c.stroke();c.fillText(num(y),2,Y(y)+3);}
    for(let j=0;j<=3;j++){let x=lo+(hi-lo)*j/3;c.textAlign='center';c.fillText(num(x),Math.min(w-20,Math.max(25,X(x))),h-19);}
    c.fillText(xlabel,w/2,h-3);c.textAlign='left';c.fillText(ylabel,left,11);
    c.save();c.beginPath();c.rect(left,top,dx,dy);c.clip();c.strokeStyle=c.fillStyle=color('--accent');c.globalAlpha=line?.9:.65;c.beginPath();
    let first=true;for(const [x,y] of pts){if(x<lo||x>hi)continue;if(line){if(first)c.moveTo(X(x),Y(y));else c.lineTo(X(x),Y(y));first=false;}else c.fillRect(X(x),Y(y),1.65,1.65);}if(line)c.stroke();
    if(model){c.globalAlpha=1;c.lineWidth=2;c.strokeStyle=color('--warn');c.beginPath();model.forEach(([x,y],i)=>i?c.lineTo(X(x),Y(y)):c.moveTo(X(x),Y(y)));c.stroke();}
    c.restore();
  };
  function zoom(f,frac){const span=Math.max((full[1]-full[0])*1e-5,Math.min(full[1]-full[0],(hi-lo)*f));const x=lo+(hi-lo)*frac;lo=Math.max(full[0],Math.min(full[1]-span,x-span*frac));hi=lo+span;draw();}
  canvas.onwheel=e=>{if(!geom)return;e.preventDefault();zoom(e.deltaY>0?1.3:.76,Math.max(0,Math.min(1,(e.offsetX-left)/geom.dx)));};
  canvas.onpointerdown=e=>{drag=[e.clientX,lo,hi];canvas.setPointerCapture(e.pointerId);};
  canvas.onpointerup=canvas.onpointercancel=()=>drag=null;
  canvas.onpointermove=e=>{if(!geom)return;if(drag){const span=drag[2]-drag[1];lo=Math.max(full[0],Math.min(full[1]-span,drag[1]-(e.clientX-drag[0])*span/geom.dx));hi=lo+span;draw();return;}let best=null,dist=Infinity;for(const p of pts){const delta=(geom.X(p[0])-e.offsetX)**2+(geom.Y(p[1])-e.offsetY)**2;if(delta<dist){dist=delta;best=p;}}tip.textContent=best&&dist<500?best.map(num).join(' · '):'';};
  canvas.onpointerleave=()=>tip.textContent='';
  const reset=()=>{[lo,hi]=full;draw();};
  canvas.onkeydown=e=>{if(['+','=','-','0'].includes(e.key)){e.preventDefault();if(e.key==='0')reset();else zoom(e.key==='-'?1.3:.76,.5);}};
  host.querySelector('button').onclick=reset;
  const observer=new ResizeObserver(()=>{if(canvas.isConnected)draw();else observer.disconnect();});observer.observe(host);draw();
}
