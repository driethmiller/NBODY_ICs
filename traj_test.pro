pro traj_test,lastfile,prefix,stepsize

  device, decompose=0
  loadct,39
  winsi=1000
  window,xsi=winsi,ysi=winsi,xpos=1700

  readsdf,lastfile,s,nobj,/nbody
  x = s.x
  y = s.y
  z = s.z
  vx = s.vx
  vy = s.vy
  vz = s.vz
  mass = s.mass
  
  r = sqrt(x^2+y^2+z^2)
  vt = dblarr(nobj)
  vr = dblarr(nobj)
  for q=0L,n_elements(r)-1 do begin
     rhat=[x[q],y[q],z[q]]/r[q]
     vr[q]=total([vx[q],vy[q],vz[q]]*rhat)
     vt[q]=sqrt(vx[q]^2+vy[q]^2+vz[q]^2-vr[q]^2)
  endfor


;  sortr = sort(r)
;  r = r[sortr]
;  vr = vr[sortr]
;  vt = vt[sortr]
;  mass = mass[sortr]
  
  wh = where(r gt 10)
  rlist = r[wh]

  sig_vr=sqrt(total(mass[wh]*(vr[wh]^2))/total(mass[wh]))
  ave_vr = mean(vr[wh])
  
  wh2 = where((r gt 10) and (vr gt ave_vr+1.6*sig_vr),nwh)
  print,"Found ",nwh," particles."
  ;print,wh2


maxit=0L
print,"Enter max time step."
read, maxit


numdumps = maxit/stepsize
counter=0

xarr = dblarr(nwh,numdumps+1)
yarr = dblarr(nwh,numdumps+1)
zarr = dblarr(nwh,numdumps+1)

index = lindgen(5000)*20
box=20
plot,x[index],y[index],psym=3,xra=[-box,box],yra=[-box,box],$
           xstyle=1,ystyle=1

for i=0L,maxit,stepsize do begin

   if (i lt 10) then begin
      fullfile = strcompress(prefix+'000'+string(i),/remove_all)
   endif else if (i lt 100) then begin
      fullfile = strcompress(prefix+'00'+string(i),/remove_all)
   endif else if (i lt 1000) then begin
      fullfile = strcompress(prefix+'0'+string(i),/remove_all)
   endif else fullfile = strcompress(prefix+string(i),/remove_all)

   readsdf,fullfile,s,nobj,/nbody

   xarr[*,counter] = s[wh2].x
   yarr[*,counter] = s[wh2].y
   zarr[*,counter] = s[wh2].z

   if (counter eq 0) then begin
      oplot,[xarr[*,counter]],[yarr[*,counter]],psym=4,color=150
   endif else oplot,[xarr[*,counter]],[yarr[*,counter]],psym=3,color=210
   counter++
endfor

for i=0,nwh-1 do begin
   last = nwh*1.d0
   count = i*1.d0
   frac = count/last
   shade=254-fix(240*count/last)
   oplot,xarr[i,*],yarr[i,*],color=shade
endfor

oplot,x[wh2],y[wh2],psym=4,color=254

dx = xarr[*,1] - xarr[*,0]
dy = yarr[*,1] - yarr[*,0]
dz = zarr[*,1] - zarr[*,0]

d = sqrt(dx^2 + dy^2 + dz^2)
readsdf,'NBODY.sdf',s0,nobj,/nbody
d2 = sqrt(s0[wh2].vx^2+s0[wh2].vy^2+s0[wh2].vz^2)

for i=0L,nwh-1 do print,d[i],d2[i]

stop
end
