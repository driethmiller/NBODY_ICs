@potential
@distributionfunction
@fit_functions
@recommend_eps
@make_snap_ICs
@gen_derivs

pro NBODYwrapper,nfw=nfw,$
                hernquist=hernquist,$
                 jaffe=jaffe,$
                 moore=moore,$
                 plummer=plummer,$
                 modelFG=modelFG,$ ; special situation for models F,G from ApJ 2004 601:37
                 readin=readin,$   ; read in alpha, beta, gamma manually
                 readme=readme,$  ; provide [alhpa,beta,gamma] as array at run time
                 old=old,$ ; use the old version of particleload
                 rejcheck=rejcheck,$ ; watch graphical rejection check
                 dfcheck=dfcheck,$   ; watch graphical rej check via distribution function
                 force_rvir=force_rvir,$ ; force a value for the virial radius
                 kazfile=kazfile,$ ; overplot Kaz models
                 skip_anal=skip_anal,$ ; skip the analysis plot at the end.
                 x,y,z,vx,vy,vz,mass,rho,$ ; these are variables, don't input numbers!
                 nparticles,raniso,rmin,rmax,totmass,$ ; must choose numbers.
                 epic_fail,$ ; a condition to exit the program gracefully.
                 read_dist=read_dist,$ ; read in the distribution function from a file
                 conc=conc ; set the virial radius according to a specified concentration
epic_fail=0
G = 1.d0

; typical values:
; nparticles: 50000
; raniso: 4/3 or 1.d10
; c: 15.d0
; rmin: 1.d-6
; rmax: 1.d2
; rhonorm: 1.d0

print,''
print,'Reading code from directory: /Users/rieth/SPH/NBODY/code3.0'
print,'Beginning NBODY setup.'
spawn,'date'
print,''

npoints=5000
if (nparticles lt npoints) then npoints=nparticles

;print,nparticles,raniso,c,rmin,rmax

if (n_elements(nparticles) eq 0) then begin
   nparticles = 10000
   raniso = 4./3.
   c = 15.d0
   rmin = 1.d-6
   rmax = 1.d2
endif

if (keyword_set(modelFG)) then begin
   concentration=15.d0
   rdecay=concentration
   rmax=concentration+3.d0*rdecay
endif

if (keyword_set(nfw)) then begin
   alpha=1
   beta=3
   gamma=1
endif else if (keyword_set(hernquist)) then begin
   alpha=1
   beta=4
   gamma=1
endif else if (keyword_set(jaffe)) then begin
   alpha=1
   beta=4
   gamma=2
endif else if (keyword_set(moore)) then begin
   alpha=1.5
   beta=3
   gamma=1.5
endif else if (keyword_set(plummer)) then begin
   alpha=2
   beta=5
   gamma=0
endif else if (keyword_set(readme)) then begin
   alpha=readme[0]
   beta=readme[1]
   gamma=readme[2]
endif else if (keyword_set(readin)) then begin
   print,'alpha = ?'
   read,alpha
   print,'beta = ?'
   read,beta
   if (beta lt 3) then begin
      print,'Warning: beta < 3 gives divergent mass profile as r -> infinity.'
   endif
   print,'gamma = ?'
   read,gamma
endif else begin
   print,''
   print,"Error: You must choose a density profile!"
   print,'Choose from: /nfw, /hernquist, /jaffe, or /readin'
   print,'   and enter as keyword parameter.'
   goto,BAILOUT
endelse

alpha=double(alpha)
beta=double(beta)
gamma=double(gamma)

; Calculate rhonorm
calc_rhonorm,alpha,beta,gamma,totmass,rmax,rhonorm

; Calculate (or force) the virial radius.
if (keyword_set(conc)) then begin
   print,'Setting virial radius by concentration: c =',conc
   virialrad,rmax,totmass,a,alpha,beta,gamma,rvir,rhonorm,conc=conc
endif else virialrad,rmax,totmass,alpha,beta,gamma,rvir,rhonorm
if (keyword_set(force_rvir)) then begin
   rvir=force_rvir
   print,'Forcing virial radius =',rvir
   print,''
endif

print,'Executing RADIALGRID'
radialgrid,rmin,rmax,npoints,r,logr

print,'Executing DENSITYPROFILE'
densityprofile,alpha,beta,gamma,rhonorm,rvir,r,density,c,rdecay

rho = density

print,'Executing MASSPROFILE'
massprofile,r,logr,rho,m_of_r,diverge
if diverge eq 1 then begin
   epic_fail=1
   goto,BAILOUT
endif

print,'Executing POTENTIAL'
;if keyword_set(hernquist) then begin
;   print,'Using analytic Hernquist potential.'
;   potential_hernquist,r,m_of_r,potential
;endif else if keyword_set(nfw) then begin
;   print,'Using analytic NFW potential.'
;   potential_nfw,r,m_of_r,potential
;endif else if keyword_set(plummer) then begin
;   print,'Using analytic Plummer potential.'
;   potential_plummer,r,potential
;endif else potential,r,logr,m_of_r,potential

potential,r,logr,m_of_r,potential

phi = -potential

if (keyword_set(read_dist)) then begin
   print,'Reading distribution function from distfunc.dat'
   readcol,'distfunc.dat',df,q
endif else begin
   print,'Executing DISTRIBUTIONFUNCTION'
;   distributionfunction_old_butnewer,rho,phi,newlogrho,newlogphi,df,r,raniso
   distributionfunction,rho,phi,newlogrho,newlogphi,df,r,raniso,$
                        alpha,beta,gamma,rvir,m_of_r,c,rdecay,rhonorm,totmass,$
                        deriv1,deriv2;,/fit;,/plot
   q=exp(newlogphi)
endelse


print,'Executing PARTICLELOAD'
if (keyword_set(rejcheck)) then begin
   particleload,r,logr,m_of_r,phi,q,df,nparticles,raniso,x,y,z,vx,vy,vz,mass,rhonorm,/rejcheck
endif else if (keyword_set(dfcheck)) then begin
   particleload,r,logr,m_of_r,phi,q,df,nparticles,raniso,x,y,z,vx,vy,vz,mass,rhonorm,/dfcheck
endif else particleload,r,logr,m_of_r,phi,q,df,nparticles,raniso,x,y,z,vx,vy,vz,mass,rhonorm

; Need a 'fake' potential as a placeholder until later.
pot_real = 5.d0

; A few checks before writing
r_real = sqrt(x^2 + y^2 + z^2)
wh = where(finite(r_real),nwh)
if (nwh ne 0) then begin
   num = nwh
   print,'Number of good particles:',num
endif else goto,BAILOUT

tpos = 0.0
iter = 0L
openw,1,'nbody.dat'
printf,1,n_elements(x),tpos,iter,G
printf,1,format='(f,f,f,g,f,f,f)',alpha,beta,gamma,raniso,rhonorm,rvir
for i=0L,n_elements(x)-1 do begin
   printf,1,format='(e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13)',$
;   printf,1,format='(f,f,f,f,f,f,f,f,f,f)',$
          x[i],y[i],z[i],vx[i],vy[i],vz[i],mass[i],pot_real
endfor
close,1

if (not keyword_set(skip_anal)) then begin
   print,'Executing ANALYZE_NBODY'
   if (keyword_set(kazfile)) then begin
      analyze_nbody,alpha,beta,gamma,x,y,z,vx,vy,vz,mass,raniso,rhonorm,rvir,kazfile=kazfile
   endif else analyze_nbody,alpha,beta,gamma,x,y,z,vx,vy,vz,mass,raniso,rhonorm,rvir
endif

; remove all NaNs from the particle list
removenan

; Use the file potential.dat to replace the fake potential of each particle
write_potential

; Check if we have created a system in virial equilibrium
virialcheck,'nbody.dat',percent,/dat

print,'Created nbody.dat'
BAILOUT:
print,''
print,"Exiting NBODY setup."
spawn,'date'
print,''

make_snap_ICs,/test,/snap1
recommend_eps

end
