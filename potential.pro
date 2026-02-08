pro potential,r,logr,m_of_r,potential

; Calculate the classical gravitational potential for a spherical model with
; enclosed mass profiles M(r). r and log r specify the radial grid, which must
; be equally spaced in logr. The gravitational constant G = 1.

G = 1.d0

; First get force law
totmass = max(m_of_r)
;f = totmass/r^2
f = G * m_of_r/r^2
dlogr=logr[1]-logr[0]

; Take density to be zero at outermost grid point and integrate inward to get
; the potential.

n=n_elements(r)
potential=dblarr(n)
potential[n-1]= - m_of_r[n-1]/r[n-1]

for i=n-2,0,-1 do begin
	potential[i]=potential[i+1]-(f[i]*r[i]+f[i+1]*r[i+1])/2.d0*dlogr
endfor

wh = where(finite(potential),nwh)
if (nwh eq -1 or nwh eq 0) then begin
   print,'Invalid potential values.'
   crash
endif

openw,1,'potential.dat'
for i=0L,n_elements(r)-1 do printf,1,r[i],potential[i]
close,1

;plot,r,potential,/xlog
end


pro potential_plummer,r,potential
  potential = -1 / sqrt(r^2 + 1.)
  openw,1,'potential.dat'
  for i=0L,n_elements(r)-1 do printf,1,r[i],potential[i]
  close,1

end

pro potential_hernquist,r,mofr,potential
  M = max(mofr)
  potential = - M / (r+1.) - M / (max(r))
  openw,1,'potential.dat'
  for i=0L,n_elements(r)-1 do printf,1,r[i],potential[i]
  close,1
end
  
pro potential_nfw,r,mofr,potential
  M = max(mofr)
  potential = - 2 * M / r * alog(r+1.) - M / (max(r))
  openw,1,'potential.dat'
  for i=0L,n_elements(r)-1 do printf,1,r[i],potential[i]
  close,1
end
