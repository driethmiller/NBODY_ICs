pro plot_SPH_pot,prefix,raniso,$
                 disp=disp,$ ; plot the dispersion profile 
                 cm=cm  ; apply a center-of-mass correction

if (n_elements(prefix) eq 0) then prefix='nbody.'
last=0L
print,'Enter last data dump number:'
read,last

str_last = strcompress(last,/remove_all)
if (last lt 1000) then str_last = '0'+strcompress(last,/remove_all)
if (last lt 100) then str_last = '00'+strcompress(last,/remove_all)
if (last lt 10) then str_last = '000'+strcompress(last,/remove_all)

fullfile = prefix+str_last

if (keyword_set(cm)) then begin
   rad=0.d0
   print,'Enter CM selection radius:'
   read,rad
   CM_adjust,fullfile,rad,fullfile+'cm'
   fullfile = fullfile+'cm'
endif

readsdf,fullfile,slast,nobj,/nbody
tlast = strcompress(sdf_getdouble(prefix+str_last,'tpos'))
readcol,'ctl_nbody.ctl',format='a,a,a,a',type,val,junk,number,/silent
wh1 = where(val eq 'epsilon',nwh1)
if (nwh1 ne -1) then eps = number[wh1]
wh2 = where(val eq 'dt',nwh2)
if (nwh2 ne -1) then dt = number[wh2]
get_CM,fullfile,50,cmvec_last


dump0 = prefix+'0000'
IC_file = 'NBODY.sdf'

readsdf,IC_file,sIC,nobj,/nbody
readsdf,dump0,s0,nobj,/nbody
readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass,pot

rIC = sqrt(sIC.x^2+sIC.y^2+sIC.z^2)
r0 = sqrt(s0.x^2+s0.y^2+s0.z^2)
r = sqrt(x^2+y^2+z^2)
rlast = sqrt(slast.x^2 + slast.y^2 + slast.z^2)

plumpot = -1/sqrt(1+r^2)

plot,r,pot,title='Plummer Model Potential',xtitle='r',ytitle='potential',/xlog,charsize=1.5
oplot,r,sIC.pot,color='0000FF'x
oplot,r,s0.pot,color='FFFF00'x
oplot,r,plumpot,color='00FF00'x
oplot,rlast,slast.pot,color='0FC0FC'x,psym=3

XYOutS,.7,.3,/normal,'Green = Theoretical Plummer',color='00FF00'x,charsize=1.5
XYOutS,.7,.25,/normal,'Red = IDL ICs',color='0000FF'x,charsize=1.5
XYOutS,.7,.2,/normal,'Cyan = SPH nbody.0000',color='FFFF00'x,charsize=1.5
XYOutS,.7,.15,/normal,'Gold = SPH '+prefix+strcompress(last,/remove_all),$
                                   color='0FC0FC'x,charsize=1.5
XYOutS,.15,.8,/normal,'r_aniso ='+strcompress(raniso,/remove_all),charsize=1.5
XYOutS,.15,.77,/normal,'dt = '+dt,charsize=1.5
XYOutS,.15,.74,/normal,'epsilon = '+eps,charsize=1.5
XYOutS,.15,.71,/normal,'time range = '+tlast,charsize=1.5


n=n_elements(r)

vrIC=dblarr(n)
vr0=dblarr(n)
vr=dblarr(n)
vrlast=dblarr(n)

vtIC=dblarr(n)
vt0=dblarr(n)
vt=dblarr(n)
vtlast=dblarr(n)

for i=0L,n_elements(r)-1 do begin

   rhatIC=[sIC[i].x,sIC[i].y,sIC[i].z]/rIC[i]
   vrIC[i]=total([sIC[i].vx,sIC[i].vy,sIC[i].vz]*rhatIC)
   vtIC[i]=sqrt(sIC[i].vx^2+sIC[i].vy^2+sIC[i].vz^2-vrIC[i]^2)

   rhat0=[s0[i].x,s0[i].y,s0[i].z]/r0[i]
   vr0[i]=total([s0[i].vx,s0[i].vy,s0[i].vz]*rhat0)
   vt0[i]=sqrt(s0[i].vx^2+s0[i].vy^2+s0[i].vz^2-vr0[i]^2)

   rhat=[x[i],y[i],z[i]]/r[i]
   vr[i]=total([vx[i],vy[i],vz[i]]*rhat)
   vt[i]=sqrt(vx[i]^2+vy[i]^2+vz[i]^2-vr[i]^2)

   rhatlast=[slast[i].x,slast[i].y,slast[i].z]/rlast[i] - cmvec_last
   vrlast[i]=total([slast[i].vx,slast[i].vy,slast[i].vz]*rhatlast)
   vtlast[i]=sqrt(slast[i].vx^2+slast[i].vy^2+slast[i].vz^2-vrlast[i]^2)

endfor


nbins=12
nperbin=n/nbins

sortr = sort(r)
r = r[sortr]
vr = vr[sortr]
mass = mass[sortr]

sortr0 = sort(r0)
r0 = r0[sortr0]
vr0 = vr0[sortr0]
mass0 = s0[sortr0].mass

sortrIC = sort(rIC)
rIC = rIC[sortrIC]
vrIC = vrIC[sortrIC]
massIC = sIC[sortrIC].mass

sortrlast = sort(rlast)
rlast = rlast(sortrlast)
vrlast = vrlast(sortrlast)
vtlast = vtlast(sortrlast)
masslast = slast[sortrlast].mass

sig_vrIC=dblarr(nbins)
sig_vr0=dblarr(nbins)
sig_vr=dblarr(nbins)
sig_vrlast = dblarr(nbins)

sig_vtIC=dblarr(nbins)
sig_vt0=dblarr(nbins)
sig_vt=dblarr(nbins)
sig_vtlast=dblarr(nbins)

ave_r=dblarr(nbins)
ave_r0=dblarr(nbins)
ave_rIC=dblarr(nbins)
ave_rlast = dblarr(nbins)

yerr_vrlast = dblarr(nbins)
yerr_vtlast = dblarr(nbins)


if (keyword_set(disp)) then begin
   window,1,xsi=1200,ysi=600

   for k=0L,nbins-1 do begin
      index=indgen(fix(nperbin))+k*nperbin

      ave_r[k]=mean(r[index])
      ave_r0[k]=mean(r0[index])
      ave_rIC[k]=mean(rIC[index])
      ave_rlast[k]=mean(rlast[index])

      sig_vr[k]=sqrt(total(mass[index]*(vr[index]^2))/total(mass[index]))

      sig_vr0[k]=sqrt(total(mass0[index]*(vr0[index]^2))/total(mass0[index]))

      sig_vrIC[k]=sqrt(total(massIC[index]*(vrIC[index]^2))/total(massIC[index]))

      sig_vrlast[k]=sqrt(total(masslast[index]*(vrlast[index]^2))/total(masslast[index]))
      yerr_vrlast[k]=sig_vrlast[k]/sqrt(nperbin)
      ; S/N ratio ~ sqrt(N)

      sig_vt[k]=sqrt(total(mass[index]*(vt[index]^2))/total(mass[index]))
      sig_vt0[k]=sqrt(total(mass0[index]*(vt0[index]^2))/total(mass0[index]))
      sig_vtIC[k]=sqrt(total(massIC[index]*(vtIC[index]^2))/total(massIC[index]))
      sig_vtlast[k]=sqrt(total(masslast[index]*(vtlast[index]^2))/total(masslast[index]))
      yerr_vtlast[k]=sig_vtlast[k]/sqrt(nperbin)

   endfor
   sigma = string('!4r'+'!3')

   B_theory = ave_r^2/(ave_r^2 + raniso^2)
   q = 2*B_theory * (1+ave_r^2)/ave_r^2
   ;sigvr_theory = sqrt(1./(6.-q) * (1+ave_r^2)^(-.5))
   ;sigvt_theory = sigvr_theory * sqrt(1.d0-q/2.d0*ave_r^2/(1+ave_r^2)) * sqrt(2)

   sigvr_theory = sqrt(1./6.)/(1.d0+ave_r^2)^(1./4.) * (1+ 0.5*(ave_r^2+1.)/(ave_r^2+raniso^2))^(1./2.)
   sigvt_theory = sigvr_theory / sqrt(1. + ave_r^2/raniso^2) * sqrt(2)

   !p.multi = [0,2,1]
   plot,ave_r,sig_vr,/xlog,psym=4,xra=[1.d-1,1.d2],title='Radial Velocity Dispersion',$
        xtitle='r',ytitle=sigma+' r',charsize=1.5
   oplot,ave_r,sigvr_theory,color='00FF00'x,psym=-3
   oplot,ave_r0,sig_vr0,psym=4,color='FFFF00'x
   oplot,ave_rIC,sig_vrIC,psym=4,color='0000FF'x,symsize=1.5
   oplot,ave_rlast,sig_vrlast,psym=4,color='0FC0FC'x
   errplot,ave_rlast,sig_vrlast-yerr_vrlast,sig_vrlast+yerr_vrlast,color='0FC0FC'x

   plot,ave_r,sig_vt,/xlog,psym=4,xra=[1.d-1,1.d2],title='Tangental Velocity Dispersion',$
        xtitle='r',ytitle=sigma+' t',charsize=1.5
   oplot,ave_r,sigvt_theory,color='00FF00'x,psym=-3
   oplot,ave_r0,sig_vt0,psym=4,color='FFFF00'x
   oplot,ave_rIC,sig_vtIC,psym=4,color='0000FF'x,symsize=1.5
   oplot,ave_rlast,sig_vtlast,psym=4,color='0FC0FC'x
   errplot,ave_rlast,sig_vtlast-yerr_vtlast,sig_vtlast+yerr_vtlast,color='0FC0FC'x

   XYOutS,.1,.3,/normal,'Green = Theoretical Plummer',color='00FF00'x,charsize=1.5
   XYOutS,.1,.25,/normal,'Red = IDL ICs',color='0000FF'x,charsize=1.5
   XYOutS,.1,.2,/normal,'Cyan = SPH nbody.0000',color='FFFF00'x,charsize=1.5
   XYOutS,.1,.15,/normal,'Gold = SPH '+prefix+strcompress(last,/remove_all),$
                                      color='0FC0FC'x,charsize=1.5

   XYOutS,.3,.85,/normal,'r_aniso ='+strcompress(raniso,/remove_all),charsize=1.5
   XYOutS,.8,.85,/normal,'r_aniso ='+strcompress(raniso,/remove_all),charsize=1.5
   !p.multi = [0,1,1]

   XYOutS,.3,.82,/normal,'dt = '+dt,charsize=1.5
   XYOutS,.3,.79,/normal,'epsilon = '+eps,charsize=1.5
   XYOutS,.3,.76,/normal,'time range = '+tlast,charsize=1.5

   XYOutS,.8,.82,/normal,'dt = '+dt,charsize=1.5
   XYOutS,.8,.79,/normal,'epsilon = '+eps,charsize=1.5
   XYOutS,.8,.76,/normal,'time range = '+tlast,charsize=1.5
   
endif




wset,0
;crash
end
