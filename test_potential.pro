pro test_potential,r,logr,m_of_r,potential

  f = m_of_r/r^2
  dlogr=logr[1]-logr[0]
  
; Take density to be zero at outermost grid point and integrate inward
; to get                         
; the potential.                                                                                      
  
  n=n_elements(r)
  potential=dblarr(n)
  potential[n-1]= - m_of_r[n-1]/r[n-1]
  
  for i=n-2,0,-1 do begin
     potential[i]=potential[i+1]-(f[i]*r[i]+f[i+1]*r[i+1])/2.d0*dlogr
  endfor
  
  ; end of original code


  n = 100000

  rmax = max(r)
  rmin = min(r)

  newr = dindgen(n)/double(n-1) * (rmax-rmin) + rmin
  invertfunction,m_of_r,r,newr,new_mofr

  logrmin = alog(rmin)
  logrmax = alog(rmax)

  newlogr = dindgen(n)/double(n-1) * (logrmax-logrmin) + logrmin

  newf = new_mofr/newr^2
  newdlogr = newlogr[1]-newlogr[0]

  new_potential=dblarr(n)
  new_potential[n-1]= - new_mofr[n-1]/newr[n-1]
  
  for i=n-2,0,-1 do begin
     new_potential[i]=new_potential[i+1]-(newf[i]*newr[i]+newf[i+1]*newr[i+1])/2.d0*newdlogr
  endfor

  plot,r,potential,/xlog
  oplot,newr,new_potential,color='0000FF'x
  
;stop
end

