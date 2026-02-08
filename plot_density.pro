pro plot_density,filename,nbins,nbody=nbody,model=model,tags=tags,psplot=psplot,nolog=nolog,$
                 gadget=gadget

  device,decompose=0
  loadct,39 ;load rainbox color table

  if (keyword_set(psplot)) then begin
   set_plot,'ps'
   device,file='rename_me.eps',/encapsulated,/color
  endif
  

  if keyword_set(nbody) then begin
     if keyword_set(gadget) then begin
        read_gadget,filename,s0,s1,s2,s3,s4,s5,tpos,iter,/snap2
        s = s1
     endif else readsdf,filename,s,nobj,/nbody
  endif else readsdf,filename,s,nobj

  r = sqrt(s.x^2+s.y^2+s.z^2)
  mass = s.mass

  sortr = sort(r)
  r = r[sortr]
  mass = mass[sortr]

  if (n_elements(nbins) eq 0) then nbins=30
  nperbin = n_elements(r)/nbins
  aver = dblarr(nbins)
  averho = dblarr(nbins)
  FOR k=0L,nbins-1 DO BEGIN
;     index=indgen(nperbin<(nperbin-(k*nperbin-n_elements(r)))>0)+k*nperbin
     index=indgen(nperbin) + k*nperbin
     aver[k]=mean(r[index])
     rmax = max(r[index])
     rmin = min(r[index])
     averho[k] = total(mass[index]) / (1.3333 * !pi * (rmax^3 - rmin^3))
  ENDFOR
  
print,averho
if keyword_set(nolog) then begin
    plot,aver,averho,title='rho(r)',ytitle='rho',xtitle='r',charsize=1.5,/nodata,$
       xra=[.1,100]
 endif else plot,aver,averho,title='rho(r)',ytitle='rho',xtitle='r',charsize=1.5,$
                 /ylog,/xlog,/nodata,xra=[.1,100]
  oplot,aver,averho,psym=ext_plotsym(/circle,/fill),color=254

; SPH particles carry a density structure tag not present in Nbody particles.
  if keyword_set(tags) then begin
     rho = s.rho
     rho = rho[sortr]
     oplot,r,rho,psym=ext_plotsym(/circle,/fill),color=150
  endif
  
; If requested, overplot the theoretical density profile.                                               
  if keyword_set(model) then begin
     array = [2.,5.,0.]
     print,'Enter alpha,beta,gamma:'
     read,array
     alpha=array[0]
     beta=array[1]
     gamma=array[2]

     totmass=total(mass)
     calc_rhonorm,alpha,beta,gamma,totmass,max(r),rhonorm
     testr = dindgen(10000)/9999. * max(r)
     dens = rhonorm / ((testr)^gamma*(1.d0+(testr)^alpha)^((beta-gamma)/alpha))

     if keyword_set(psplot) then begin
        oplot,testr,dens,color=60,thick=2
     endif else oplot,testr,dens,color=200,thick=2
  endif


  if (keyword_set(psplot)) then begin
     device,/close
     set_plot,'x'
  endif

  loadct,0

end
