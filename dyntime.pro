pro invertfunction_old,xold,yold,ynew,xnew

; Take y(x) tabulated on a grid of x values and return x(y) tabulated
; on a                              
; grid of y values. Uses a simple linear interpolation. This can also
; be used                           
; as a utility for interpolation alone. Error trapping is not
; graceful; code                            
; simply stops if you run off the end of the table.                                                     

ny=n_elements(ynew)
xnew=dblarr(ny)
tiny=1.d-12     ; ----- Arbitrary; not guaranteed to work in all applications!                          

for j=0L,ny-1 do begin
   y=ynew[j]
   diff=y-yold
   wh=where(abs(diff) lt tiny,nwh)
   if (nwh ne 0) then begin
      i=wh[0]
      xnew[j]=xold[i]
   endif else begin
      z=diff*shift(diff,-1)
      wh=where(z le 0.,nwh)
      if(nwh eq 0) then begin
         print,"STOP: Attempt to extrapolate past end of table."
         stop
                                ;crash                                                                  
      endif
      i=wh[0]
      xnew[j]=xold[i]+(y-yold[i])*(xold[i+1]-xold[i]) $
              /(yold[i+1]-yold[i])
   endelse
endfor

return
end


pro dyntime,filename,orbit=orbit

  if (n_elements(filename) eq 0) then filename='NBODY.sdf'
  readsdf,filename,s,nobj,/nbody
  x=s.x
  y=s.y
  z=s.z
  vx=s.vx
  vy=s.vy
  vz=s.vz
  mass=s.mass
  pot=s.pot

  r = sqrt(x^2+y^2+z^2)
  sortr = sort(r)
  r = r[sortr]
  mass = mass[sortr]

  ; calculate half-mass radius
  totmass = total(mass)
  rh=0.d0
  enc_mass=0.d0
  i=0L
  while (enc_mass lt totmass/2.d0) do begin
     i=i+2
     wh = where(r le r[i])
     enc_mass = total(mass[wh])
     rh=r[i]
     print,'Half-mass = '+strcompress(totmass/2.d0,/remove_all),$
           '      Enc_mass = '+strcompress(enc_mass,/remove_all),$
           '      R = '+strcompress(r[i],/remove_all)
  endwhile

  G = 1.d0
  rho = totmass/2.d0 / (4./3. * !dpi * rh^3)
  tdyn = sqrt((3.d0*!dpi)/(16.d0*G*rho))

  rho_total = totmass / (4./3. *!dpi * max(r)^3)
  tdyn_total = sqrt((3.d0*!dpi)/(16.d0*G*rho_total))
  

  print,''
  print,'Dynamical time from half-mass radius: ',tdyn

  if (keyword_set(orbit)) then begin
     readcol,'potential.dat',format='d,d',rpot,filepot,/silent
     filepot=-filepot
     invertfunction_old,filepot,rpot,rh,vc_pot
     vc = sqrt(2*vc_pot)
     th = 2.*!dpi*rh/vc
     print,'Orbital timescale: ',th
  endif

  print,''

  
end

