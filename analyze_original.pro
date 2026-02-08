pro analyze_original

filename='asdf'
print,'Enter file name:'
read,filename
readcol,filename,format='f,f,f,d',alpha,beta,gamma,raniso
alpha=alpha[0]
beta=beta[0]
gamma=gamma[0]
raniso=raniso[0]
readcol,filename,format='d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass

colors,red,pink,gold,yellow,mint,green,bluegreen,cyan,superblue,blue,indigo,lavender,magenta,purple

npart=n_elements(x)

r = sqrt(x^2 + y^2 + z^2)

logr = alog10(r)
vt = dblarr(npart)
vr = dblarr(npart)

for i=0L,n_elements(r)-1 do begin
   rhat=[x[i],y[i],z[i]]/r[i]
   vr[i]=total([vx[i],vy[i],vz[i]]*rhat)
   vt[i]=sqrt(vx[i]^2+vy[i]^2+vz[i]^2-vr[i]^2)
endfor

sortr = sort(r)
r = r[sortr]
logr = logr[sortr]
vr = vr[sortr]
vt = vt[sortr]
mass = mass[sortr]
x = x[sortr]
y = y[sortr]
z = z[sortr]
vx = vx[sortr]
vy = vy[sortr]
vz = vz[sortr]

nbins=100
nperbin = n_elements(r)/nbins
ave_r = dblarr(nbins)
ave_rho = dblarr(nbins)
ave_vr = dblarr(nbins)
ave_vt = dblarr(nbins)
sig_vr = dblarr(nbins)
sig_vt = dblarr(nbins)

FOR k=0L,nbins-1 DO BEGIN

   ;index=indgen(nperbin<(nperbin-(k*nperbin-n_elements(r)))>0)+k*nperbin
   index=indgen(fix(nperbin))+k*nperbin
   ave_r[k]=mean(r[index])

   shellmass = total(mass[index])
   rmax = max(r[index])
   rmin = min(r[index])
   shellvol = 4./3. * !dpi * (rmax^3 - rmin^3)

   ave_rho[k] = shellmass / shellvol

   ave_vr[k]=mean(vr[index])
   ave_vt[k]=mean(vt[index])
   
;   sig_vr[k]=stdev(vr[index])
;   sig_vt[k]=stdev(vt[index])

   sig_vr[k]=sqrt(total(mass[index]*(vr[index]^2))/total(mass[index]))
   sig_vt[k]=sqrt(total(mass[index]*(vt[index]^2))/total(mass[index]))
ENDFOR

; calculate the theoretical density profile
rho_theory=1/(r^gamma * (1+r^alpha)^((beta-gamma)/alpha))

plot,alog10(ave_r),alog10(ave_rho),psym=-4
oplot,logr,alog10(rho_theory),psym=3,color=yellow


;crash
;end

;pro junk


; calculate the anisotropy parameter
B = 1 - (0.5*sig_vt^2 / sig_vr^2)
B_theory = r^2/(r^2 + raniso^2)

; some shortcuts for printing Greek letters on the plot
sigma = string('!4r'+'!3')
beta1 = string('!4b'+'!3')

win,1000

!p.multi=[0,2,2]

; **************************************************************************                            
; ****** DENSITY PLOT ********                                                                          
plot,alog10(ave_r),alog10(ave_rho),psym=-4,charsize=1.5,$
     title='NBODY Density, '+strcompress(npart,/remove_all)+' Particles',$
     xtitle='log10(r)',ytitle='log10(rho)'

oplot,logr,alog10(rho_theory),psym=3,color=yellow

; *******************************************************************************                       
; ****** RADIAL VELOCTIY DISPERSION PLOT **********                                                     
plot,alog10(ave_r),sig_vr,psym=-4,charsize=1.5,$
     title='NBODY Velocity Dispersion (radial)',xtitle='log10(r)',ytitle=sigma+' r'

if ((alpha eq 2) and (beta eq 5) and (gamma eq 0)) then begin
   sigr_theory1 = sqrt(1./1.3 * (1+r^2)^(-.5))
   sigr_theory2 = sqrt(1./6. * (1+r^2)^(-.5))
   sigr_theory3 = sqrt((1+r^2)^(-.5))
   oplot,alog10(r),sigr_theory1,psym=-3,color=yellow
   oplot,alog10(r),sigr_theory2,psym=-3,color=red
   oplot,alog10(r),sigr_theory3,psym=-3,color=green
endif


; ************************************************************************                              
; ****** TANGENTAL VELOCITY DISPERSION PLOT ********                                                    
plot,alog10(ave_r),sig_vt,psym=-4,charsize=1.5,$
     title='NBODY Velocity Dispersion (tangental)',xtitle='log10(r)',ytitle=sigma+' t'

; ***************************************************************************                           

; ****** ANISOTROPY PLOT *************
plot,alog10(ave_r),B,psym=-4,charsize=1.5,$
     title='NBODY Anisotropy Parameter',xtitle='log10(r)',ytitle=beta1+'(r)',yra=[-1,1]


oplot,alog10(r),B_theory,psym=-3,color=yellow


; ****** FINISHED PLOTTING ********                                                                     
; ****************************************************************************                          
!p.multi=[0,1,1]

end
