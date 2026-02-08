pro analyze_nbody,alpha,beta,gamma,x,y,z,vx,vy,vz,mass,raniso,rhonorm,rvir,$
                  psplot=psplot,$
                  readin=readin,$
                  kazfile=kazfile,$
                  old=old,$
                  aniso=aniso,$
                  dist=dist,$
                  logbin=logbin


; if specified, then read in from ascii file
if (keyword_set(readin)) then begin
   if (n_elements(readin) eq 0) then begin
      filename='nbody.dat'
      print,'Enter file name:'
      read,filename
   endif else filename = readin
   readcol,filename,format='d,d,d,d,d,d,d',alpha,beta,gamma,raniso,rhonorm,rvir
   alpha=alpha[0]
   beta=beta[0]
   gamma=gamma[0]
   raniso=raniso[0]
   rhonorm=rhonorm[0]
   rvir = rvir[0]
   readcol,filename,format='d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass,skip=2
endif

print,'rvir = ',rvir

model=return_model(alpha,beta,gamma)

print,''
print,'Model: '+model
print,'Total Mass: '+strcompress(total(mass),/remove_all)

npart=n_elements(x)
r = sqrt(x^2 + y^2 + z^2)

whr = where(r gt rvir,nwhr)
print,nwhr,' of ',strcompress(n_elements(r),/remove_all),' particles outside virial radius.'
print,''

logr = alog10(r)
vt = dblarr(npart)
vr = dblarr(npart)

for i=0L,n_elements(r)-1 do begin
   rhat=[x[i],y[i],z[i]]/r[i]
   vr[i]=total([vx[i],vy[i],vz[i]]*rhat)
   vt[i]=sqrt(vx[i]^2+vy[i]^2+vz[i]^2-vr[i]^2)
endfor

; sort the elements of r into increasing r, and sort other vectors to match
sortr = sort(r)
r = r[sortr]
logr = logr[sortr]
logrmax = max(logr)
logrmin = min(logr)
vr = vr[sortr]
vt = vt[sortr]
mass = mass[sortr]

nbins=30
nperbin = n_elements(r)/nbins
binsize = (logrmax - logrmin) / nbins

ave_r = dblarr(nbins)
ave_rho = dblarr(nbins)
ave_vr = dblarr(nbins)
ave_vt = dblarr(nbins)
sig_vr = dblarr(nbins)
sig_vt = dblarr(nbins)
yerr_vr = dblarr(nbins)
yerr_vt = dblarr(nbins)

white='FFFFFF'x
black='000000'x
red='0000FF'x
pink='FFCCFF'x
gold='0FC0FC'x
yellow='00FFFF'x
mint='CCFFCC'x
green='00FF00'x
bluegreen='C0FC0F'x
cyan='FFFF00'x
superblue='F0CF0C'x
blue='FF0000'x
indigo='FF9999'x
lavender='FFCCCC'x
magenta='CC00CC'x
purple='FF00FF'x

FOR k=0L,nbins-1 DO BEGIN
   ; bin the values of interest according to radial shells
   ;index=indgen(nperbin<(nperbin-(k*nperbin-n_elements(r)))>0)+k*nperbin
   if keyword_set(logbin) then begin
      index = where( (logr ge logrmin+k*binsize) and (logr lt logrmin+(k+1)*binsize),nwh )
      if nwh eq 0 then begin
         print,'No particles in bin.'
         index = previndex
      endif else print,'Particles in bin: ',nwh
   endif else index=indgen(long(nperbin))+k*nperbin
   
   ave_r[k]=mean(r[index])

   shellmass = total(mass[index])
   rmax = max(r[index])
   rmin = min(r[index])
   shellvol = 4./3. * !dpi * (rmax^3 - rmin^3)

   ave_rho[k] = shellmass / shellvol

   ave_vr[k]=mean(vr[index])
   ave_vt[k]=mean(vt[index])

   sig_vr[k]=sqrt(total(mass[index]*(vr[index]^2))/total(mass[index]))
   sig_vt[k]=sqrt(total(mass[index]*(vt[index]^2))/total(mass[index]))

   yerr_vr[k] = sig_vr[k]/sqrt(nperbin)
   yerr_vt[k] = sig_vt[k]/sqrt(nperbin)

   previndex = index
ENDFOR

; calculate the theoretical density profile
rho_theory=rhonorm/((r)^gamma * (1+(r)^alpha)^((beta-gamma)/alpha))
; some other things to overplot on density
line = [1.d-20,1.d20]
rvir_vec = [rvir,rvir]


; calculate the anisotropy parameter
B = 1 - (0.5*sig_vt^2 / sig_vr^2)
B_theory = r^2/(r^2 + raniso^2)

; some shortcuts for printing Greek letters on the plot
sigma = string('!4r'+'!3')
beta1 = string('!4b'+'!3')

window,xsi=800,ysi=800,xpos=100,ypos=100

if (keyword_set(psplot)) then begin
   set_plot,'ps'
   device,file='rename_me.eps',/encapsulated,/color
endif

; option for overplotting data from Kazantzidis et al 2004
if (keyword_set(kazfile)) then begin
   ;kazfile='asdf'
   ;print,'Enter additional data file to read:'
   ;read,kazfile
   kaz_location = '/Users/rieth/SPH/NBODY/datfiles/'
   kaz = kaz_location+kazfile
   readcol,kaz,format='d,d,d,d',kaz_logr,kaz_logrho,kaz_sigr,kaz_B
   kaz_sigt = kaz_sigr * sqrt(2*(1-kaz_B))
endif

if (keyword_set(dist)) then goto, SKIPPLOT
!p.multi=[0,2,2]
!y.omargin = [2,5]

; **************************************************************************
; ****** DENSITY PLOT ********
xmin = min(alog10(ave_r))
xmax = max(alog10([ave_r,rvir]))
plot,alog10(ave_r),alog10(ave_rho),psym=-4,charsize=1.5,$
     title='NBODY Density, '+strcompress(npart,/remove_all)+' Particles',$
     xtitle='log10(r)',ytitle='log10(rho)',xra=[xmin,xmax]

if (keyword_set(kazfile)) then begin
   oplot,kaz_logr,kaz_logrho,psym=4,color=red
   XYOutS,0.1,0.58,/Normal,kazfile,charsize=1.5,color=red
endif
oplot,logr,alog10(rho_theory),psym=-3,color=yellow
oplot,alog10(rvir_vec),alog10(line),color=green
XYOutS,0.12,0.56,/Normal,'virial radius',charsize=1.5,color=green

; *******************************************************************************
; ****** RADIAL VELOCTIY DISPERSION PLOT **********
plot,alog10(ave_r),sig_vr,psym=4,charsize=1.5,$
     title='NBODY Velocity Dispersion (radial)',xtitle='log10(r)',ytitle=sigma+' r'
errplot,alog10(ave_r),sig_vr-yerr_vr,sig_vr+yerr_vr

if (keyword_set(kazfile)) then begin
   oplot,kaz_logr,kaz_sigr,psym=4,color=red
   XYOutS,0.61,0.58,/Normal,'Data',charsize=1.5
   XYOutS,0.61,0.56,/Normal,kazfile,charsize=1.5,color=red
endif

; Do this only if using a Dejonghe Plummer model
; (MNRAS 1987 224:13)
if ((alpha eq 2) and (beta eq 5) and (gamma eq 0)$
    and (1.d0-total(mass) lt 1.d-3)) then begin
   q = 2*B_theory * (1+r^2)/r^2
   sigr_theory1 = sqrt(1./(6.-q) * (1+r^2)^(-.5))
   ;sigr_theory1 = sqrt(1./6. * (1+r^2)^(-.5))
   oplot,alog10(r),sigr_theory1,psym=-3,color=yellow
endif


; ************************************************************************
; ****** TANGENTAL VELOCITY DISPERSION PLOT ********
plot,alog10(ave_r),sig_vt,psym=4,charsize=1.5,$
     title='NBODY Velocity Dispersion (tangental)',xtitle='log10(r)',ytitle=sigma+' t'
errplot,alog10(ave_r),sig_vt-yerr_vt,sig_vt+yerr_vt

; if specified, plot sig_vr overtop of sig_vt
if (keyword_set(aniso)) then oplot,alog10(ave_r),sig_vr,psym=-4,color=red

if (keyword_set(kazfile)) then begin
   oplot,kaz_logr,kaz_sigt,psym=4,color=red
   XYOutS,0.11,0.13,/Normal,'Data',charsize=1.5
   XYOutS,0.11,0.11,/Normal,kazfile,charsize=1.5,color=red
endif

; Do this only if using a Dejonghe Plummer model
if ((alpha eq 2) and (beta eq 5) and (gamma eq 0)$
    and (fix(total(mass)) eq 1.) ) then begin
   a = 1.d0  ; if the scale radius is not 1, then change this.
   q = 2*B_theory * (1+r^2)/r^2
   sigt_theory1 = sqrt(2./(6.-q) * (a^2+r^2)^(-.5) * (1-q/2 * (r^2/(1+r^2))))
   oplot,alog10(r),sigt_theory1,psym=-3,color=yellow
endif



; ***************************************************************************
; ****** ANISOTROPY PLOT *************
plot,alog10(ave_r),B,psym=-4,charsize=1.5,$
     title='NBODY Anisotropy Parameter',xtitle='log10(r)',ytitle=beta1+'(r)',yra=[-1.2,1.2]


oplot,alog10(r),B_theory,psym=-3,color=yellow

if (keyword_set(kazfile)) then begin
   oplot,kaz_logr,kaz_B,psym=4,color=red
   XYOutS,0.61,0.13,/Normal,'Data',charsize=1.5
   XYOutS,0.61,0.11,/Normal,kazfile,charsize=1.5,color=red
endif

; ****** FINISHED PLOTTING ********
; ****************************************************************************
XYOutS, 0.5, 0.95, /Normal, model + ', Raniso ='+strn(raniso), Alignment=0.5, Charsize=2.5
!p.multi=[0,1,1]

SKIPPLOT:



if (keyword_set(psplot)) then begin
   device,/close
   set_plot,'x'
endif

end
