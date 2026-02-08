pro check_momentum,prefix,stepsize,nbody=nbody,total=total,gadget=gadget

print,"Enter max time step."
read, maxit

winsize=600
window,0,xsi=3*winsize,ysi=1.5*winsize

device, decompose=0
loadct,39

totalpx = dblarr(maxit/stepsize+1)
totalpy = dblarr(maxit/stepsize+1)
totalpz = dblarr(maxit/stepsize+1)
totalp = dblarr(maxit/stepsize+1)

totalE = dblarr(maxit/stepsize+1)
time = dblarr(maxit/stepsize+1)
cm_driftv = dblarr(maxit/stepsize+1)
rms_v = dblarr(maxit/stepsize+1)

PE = dblarr(maxit/stepsize+1)
KE = dblarr(maxit/stepsize+1)

totalL = dblarr(maxit/stepsize+1)

counter=0
!p.multi=[0,3,1]
for i=0L,maxit,stepsize do begin
   if (keyword_set(gadget)) then begin
      if (i lt 10) then begin
         fullfile = strcompress(prefix+'00'+string(i),/remove_all)
      endif else if (i lt 100) then begin
         fullfile = strcompress(prefix+'0'+string(i),/remove_all)
      endif else fullfile = strcompress(prefix+string(i),/remove_all)
      read_gadget,fullfile,s0,s1,s2,s3,s4,s5,tpos,iter,/snap2
      s = s1
      nobj = n_elements(s)
   endif else begin
      if (i lt 10) then begin
         fullfile = strcompress(prefix+'000'+string(i),/remove_all)
      endif else if (i lt 100) then begin
         fullfile = strcompress(prefix+'00'+string(i),/remove_all)
      endif else if (i lt 1000) then begin
         fullfile = strcompress(prefix+'0'+string(i),/remove_all)
      endif else fullfile = strcompress(prefix+string(i),/remove_all)
      readsdf,fullfile,s,nobj,tpos,iter,/nbody
   endelse

   
   ; some stuff for color indexing                                                                 
   last = 1.*maxit/(1.*stepsize)
   count = 1.*i/(1.*stepsize)
   frac = count/last

   x = s.x
   y = s.y
   z = s.z

   vx = s.vx
   vy = s.vy
   vz = s.vz

   px = s.mass * s.vx
   py = s.mass * s.vy
   pz = s.mass * s.vz

   KE[counter] = total(0.5 * s.mass * (s.vx^2 + s.vy^2 + s.vz^2)) 
   PE[counter] = 0.5*total(s.mass * s.pot)

   ;;print,''
   ;;print,KE[counter]
   ;;print,PE[counter]
   ;;print,''

   v = sqrt(s.vx^2 + s.vy^2 + s.vz^2)
   rms_v[counter] = sqrt(total(v^2)/n_elements(v))
   
   L = dblarr(n_elements(x),3)
   for j=0L,n_elements(x)-1 do begin
      L[j] = s[j].mass * cross3d([x[j],y[j],z[j]],[vx[j],vy[j],vz[j]])
   endfor
   L2 = dot3d(L,L)
   absL=sqrt(L2)

   totalpx[counter] = total(px)
   totalpy[counter] = total(py)
   totalpz[counter] = total(pz)

   totalL[counter] = total(absL)

   totalp[counter] = sqrt(totalpx[counter]^2 + totalpy[counter]^2 + totalpz[counter]^2)
   cm_driftv[counter] = totalp[counter] / total(s.mass)

   if keyword_set(gadget) then begin
      time[counter] = tpos
   endif else time[counter] = sdf_getdouble(fullfile,'tpos')

   counter = counter+1
   last_time = i
endfor

if keyword_set(gadget) then begin
   print,'Enter name of control file, located one directory higher:'
   ctlfile = ''
   read,ctlfile
   readcol,ctlfile,format='a,a',param,val,/silent
   wh1 = where(param eq 'SofteningHalo',nwh1)
   if (nwh1 ne -1) then eps = val[wh1]
   wh2 = where(param eq 'MaxSizeTimestep',nwh2)
   wh3 = where(param eq 'MinSizeTimestep',nwh3)
   if (nwh2 ne -1 and nwh3 ne -1) then dt = val[wh3]+'<dt<'+val[wh2]
endif else begin
   readcol,'ctl_nbody.ctl',format='a,a,a,a',type,val,junk,number,/silent
   wh1 = where(val eq 'epsilon',nwh1)
   if (nwh1 ne -1) then eps = number[wh1]
   wh2 = where(val eq 'dt',nwh2)
   if (nwh2 ne -1) then dt = number[wh2]
endelse

!p.multi=[0,1,1]

!p.multi=[0,3,3]
plot,time,totalpx,psym=-4,title='X Total Momentum Check',xtitle='Time',ytitle='Total px',charsize=3
plot,time,totalpy,psym=-4,title='Y Total Momentum Check',xtitle='Time',ytitle='Total py',charsize=3
plot,time,totalpz,psym=-4,title='Z Total Momentum Check',xtitle='Time',ytitle='Total pz',charsize=3
plot,time,totalp,psym=-4,title='Total Momentum Check',xtitle='Time',ytitle='Total p',charsize=3
dp = max(totalp) - min(totalp)
consp = (1 - abs(dp/mean(totalp))) * 100
XYOutS,0.23,0.42,/Normal,'% Cons: '+strcompress(consp,/remove_all),charsize=1.5

Emax=max([KE,PE])
Emin=min([KE,PE])
plot,time,KE,psym=-3,title='Virial Energy Check',xtitle='Time',ytitle='Total E',charsize=3,$
     yra=[Emin,Emax]
oplot,time,PE,psym=-3,color=254 
oplot,time,2*KE+PE,psym=-3,color=150
XYOutS,0.57,0.57,/Normal,'Kinetic Energy',charsize=1.5
XYOutS,0.57,0.5,/Normal,'Virial Sum',charsize=1.5,color=150
XYOutS,0.57,0.42,/Normal,'Potential Energy',charsize=1.5,color=254


vmax=max([rms_v,cm_driftv])
vmin=min([rms_v,cm_driftv])
plot,time,cm_driftv,psym=-3,title='Drift Velocity Check',xtitle='Time',ytitle="Velocity",$
     yra=[vmin,vmax],charsize=3,/ylog
oplot,time,rms_v,psym=-3,color=254
XYOutS,0.8,0.57,/Normal,'RMS Velocity',charsize=1.5,color=254
XYOutS,0.8,0.42,/Normal,'CM Drift Velocity',charsize=1.5

plot,time,totalL,psym=-4,title='Total Ang Momentum Check (L)',xtitle='Time',$
     ytitle='Angular Momentum',charsize=3
devl = stdev(totalL)
consl = 100-devl*100
XYOutS,0.22,0.09,/Normal,'% Cons: '+strcompress(consl,/remove_all),charsize=1.5

plot,time,KE+PE,psym=-3,title='Energy Conservation Check',charsize=3,xtitle='Time',ytitle='Energy'
dE = max(KE+PE)-min(KE+PE)
cons = (1-abs(dE / (KE[0]+PE[0]))) * 100
XYOutS,0.55,0.09,/Normal,'% Cons: '+strcompress(cons,/remove_all),charsize=1.5
XYOutS,0.4,0.27,/Normal,'Epsilon = '+eps,charsize=1.5
XYOutS,0.4,0.25,/Normal,'dt = '+dt,charsize=1.5
XYOutS,0.4,0.23,/Normal,'# timesteps: '+strcompress(last_time,/remove_all),charsize=1.5
!p.multi=[0,1,1]

end
