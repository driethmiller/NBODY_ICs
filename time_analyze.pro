@/Volumes/rieth/Gadget-2.0.6/Gadget2/read_gadget.pro
@CM_adjust

pro time_analyze,prefix,stepsize,cm=cm,kazfile=kazfile,singlefile=singlefile,$
                 gadget=gadget,snap2=snap2,keepID=keepID,logbin=logbin

; Read in the nbody.dat file
openr,1,'nbody.dat'
readf,1,npart,tpos0,iter
readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
close,1

; Prepare some model information for later
model=return_model(alpha,beta,gamma)

maxit=0L
if (keyword_set(singlefile)) then begin
   maxit = stepsize
endif else begin
   print,"Enter max time step."
   read, maxit
endelse

window,xsi=1000,ysi=1000,xpos=2000,ypos=100
device, decompose=0
loadct,39

counter=0
!p.multi=[0,2,2]
!y.omargin = [2,10]
for i=0L,maxit,stepsize do begin

   if (keyword_set(gadget)) then begin
      if (i lt 10) then begin
         fullfile = strcompress(prefix+'00'+string(i),/remove_all)
      endif else if (i lt 100) then begin
         fullfile = strcompress(prefix+'0'+string(i),/remove_all)
      endif else fullfile = strcompress(prefix+string(i),/remove_all)
      read_gadget,fullfile,s0,s1,s2,s3,s4,s5,tpos,iter,snap2=snap2
      s = s1
      nobj = n_elements(s)
   endif else begin
      print,'This shouldnt happen!'
      if (i lt 10) then begin
         fullfile = strcompress(prefix+'000'+string(i),/remove_all)
      endif else if (i lt 100) then begin
         fullfile = strcompress(prefix+'00'+string(i),/remove_all)
      endif else if (i lt 1000) then begin
         fullfile = strcompress(prefix+'0'+string(i),/remove_all)
      endif else fullfile = strcompress(prefix+string(i),/remove_all)
      readsdf,fullfile,s,nobj,tpos,iter,/nbody
   endelse

   ;;some stuff for color indexing
   last = 1.*maxit/(1.*stepsize)
   count = 1.*i/(1.*stepsize)
   frac = count/last
   shade=254-fix(240*count/last)
   if (maxit eq stepsize) then shade=254

   if keyword_set(cm) then begin
      get_CM,fullfile,80,cmvec,/dat
   endif else cmvec = [0.0, 0.0, 0.0]

   getr,s,r
   wh = where(r gt 0)
   s = s[wh]
   print,'maxr = ',max(r)

   x = s.x - cmvec[0]
   y = s.y - cmvec[1]
   z = s.z - cmvec[2]
   vx = s.vx
   vy = s.vy
   vz = s.vz
   mass = s.mass
   
   npart=n_elements(x)
   
   r = sqrt(x^2 + y^2 + z^2)
   
   logr = alog10(r)
   vt = dblarr(npart)
   vr = dblarr(npart)
   
   for q=0L,n_elements(r)-1 do begin
      rhat=[x[q],y[q],z[q]]/r[q]
      vr[q]=total([vx[q],vy[q],vz[q]]*rhat)
      vt[q]=sqrt(vx[q]^2+vy[q]^2+vz[q]^2-vr[q]^2)
   endfor
   
   ;; sort the elements of r into increasing r, and sort other vectors to match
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
     
   FOR k=0L,nbins-1 DO BEGIN
   ;; bin the values of interest according to radial shells
   ;;index=indgen(nperbin<(nperbin-(k*nperbin-n_elements(r)))>0)+k*nperbin
      
      if keyword_set(logbin) then begin
         index = where( (logr ge logrmin+k*binsize) and (logr lt logrmin+(k+1)*binsize),nperbin )
         if nperbin eq 0 then begin
            print,'No particles in bin.'
            index = previndex
         endif else print,'Particles in bin: ',nperbin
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
     
   if keyword_set(keepID) then begin
      openw,1,'badIDs.dat'
      wh = where( logr ge 0.8 * logrmax, nwh )
      sID = s[wh]
      for ii = 0,n_elements(sID.x)-1 do begin
         printf,1,format='(e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,i)',$
                sID[ii].x,sID[ii].y,sID[ii].z,sID[ii].vx,sID[ii].vy,sID[ii].vz,sID[ii].mass,$
                sID[ii].pot,sID[ii].ID
      endfor
      close,1
   endif
   
;; calculate the theoretical density profile
   rho_theory=rhonorm/((r)^gamma * (1+(r)^alpha)^((beta-gamma)/alpha))
;; some other things to overplot on density
   line = [1.d-20,1.d20]
   rvir_vec = [rvir,rvir]
   

;; calculate the anisotropy parameter
   B = 1 - (0.5*sig_vt^2 / sig_vr^2)
   B_theory = r^2/(r^2 + raniso^2)

;; some shortcuts for printing Greek letters on the plot
   sigma = string('!4r'+'!3')
   beta1 = string('!4b'+'!3')



;; **************************************************************************
;; ****** DENSITY PLOT ********
   xmin = min(alog10(ave_r))
   xmax = max(alog10([ave_r,rvir]))
   if (i eq 0) then begin
      plot,alog10(ave_r),alog10(ave_rho),psym=-4,charsize=1.5,$
           title='NBODY Density, '+strcompress(npart,/remove_all)+' Particles',$
           xtitle='log10(r)',ytitle='log10(rho)',xra=[xmin,xmax]
      oplot,logr,alog10(rho_theory),psym=-3,color=190
      p1 = !P & x1 = !X & y1 = !Y
   endif else if (i ne 0) then begin
      !P = p1 & !X = x1 & !Y = y1
      oplot,alog10(ave_r),alog10(ave_rho),psym=-4,color=shade
   endif
   
;; *******************************************************************************
;; ****** RADIAL VELOCTIY DISPERSION PLOT **********
   if (i eq 0) then begin
      plot,alog10(ave_r),sig_vr,psym=4,charsize=1.5,$
           title='NBODY Velocity Dispersion (radial)',xtitle='log10(r)',ytitle=sigma+' r'
      errplot,alog10(ave_r),sig_vr-yerr_vr,sig_vr+yerr_vr
      p2 = !P & x2 = !X & y2 = !Y
   endif else if (i ne 0) then begin
      !P = p2 & !X = x2 & !Y = y2
      oplot,alog10(ave_r),sig_vr,psym=-4,color=shade
      errplot,alog10(ave_r),sig_vr-yerr_vr,sig_vr+yerr_vr,color=shade
   endif
   
;; ************************************************************************
;; ****** TANGENTAL VELOCITY DISPERSION PLOT ********
   if (i eq 0) then begin
      plot,alog10(ave_r),sig_vt,psym=4,charsize=1.5,$
           title='NBODY Velocity Dispersion (tangental)',xtitle='log10(r)',ytitle=sigma+' t'
      errplot,alog10(ave_r),sig_vt-yerr_vt,sig_vt+yerr_vt
      p3 = !P & x3 = !X & y3 = !Y
   endif else if (i ne 0) then begin
      !P = p3 & !X = x3 & !Y = y3
      oplot,alog10(ave_r),sig_vt,psym=-4,color=shade
      errplot,alog10(ave_r),sig_vt-yerr_vt,sig_vt+yerr_vt,color=shade
   endif
   

;; ***************************************************************************
;; ****** ANISOTROPY PLOT *************
   if (i eq 0) then begin
      plot,alog10(ave_r),B,psym=-4,charsize=1.5,$
           title='NBODY Anisotropy Parameter',xtitle='log10(r)',ytitle=beta1+'(r)',yra=[-1.2,1.2]
      oplot,alog10(r),B_theory,psym=-3,color=190
      p4 = !P & x4 = !X & y4 = !Y
      
   endif else if (i ne 0) then begin
      !P = p4 & !X = x4 & !Y = y4
      oplot,alog10(ave_r),B,psym=-4,color=shade
   endif
   

   if (maxit eq stepsize and not keyword_set(kazfile)) then begin
      XYOutS,0.13,0.55,/Normal,"ICs: white",charsize=1.5
      XYOutS,0.13,0.53,/Normal,"Final Dump: red",charsize=1.5,color=shade
   endif
   
;; ****** FINISHED PLOTTING ********
;; ****************************************************************************
   print,'i = ',i
   print,''
   counter++
   wait,1

endfor

XYOutS, 0.5, 0.95, /Normal, model + ', Raniso ='+strn(raniso), Alignment=0.5, Charsize=2.5
XYOutS, 0.5, 0.91, /Normal, 'Time Range: '+strn(tpos), Alignment=0.5, Charsize=2.5

;; Overplot Kazantzidis data if specified
if (keyword_set(kazfile)) then begin
   kaz_location = '/Users/rieth/SPH/NBODY/datfiles/'
   kaz = kaz_location+kazfile
   readcol,kaz,format='d,d,d,d',kaz_logr,kaz_logrho,kaz_sigr,kaz_B
   kaz_sigt = kaz_sigr * sqrt(2*(1-kaz_B))

   red=254

   !P = p1 & !X = x1 & !Y = y1
   oplot,kaz_logr,kaz_logrho,psym=4,color=red
   XYOutS,0.1,0.58,/Normal,kazfile,charsize=1.5,color=red

   !P = p2 & !X = x2 & !Y = y2
   oplot,kaz_logr,kaz_sigr,psym=4,color=red
   XYOutS,0.61,0.56,/Normal,kazfile,charsize=1.5,color=red

   !P = p3 & !X = x3 & !Y = y3
   oplot,kaz_logr,kaz_sigt,psym=4,color=red
   XYOutS,0.11,0.11,/Normal,kazfile,charsize=1.5,color=red

    !P = p4 & !X = x4 & !Y = y4
    oplot,kaz_logr,kaz_B,psym=4,color=red
   XYOutS,0.61,0.11,/Normal,kazfile,charsize=1.5,color=red
endif

!p.multi=[0,1,1]
!y.omargin = [0,0]

end
