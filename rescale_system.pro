pro rescale_system,filename,length=length,mass=mass,plot=plot

 ; This routine will scale the PHYSICAL SYSTEM, and not the units of an
 ; Nbody IC's dump. See Dave's notebook page 125.

  ; We will resize the length to new_rmax as specified, and adjust the
  ; velocities accordingly, leaving the mass alone.

  if n_elements(filename) eq 0 then filename = 'nbody.dat'

  openr,1,filename
  readf,1,npart,tpos,iter,g
  npart = long(npart)
  iter = long(iter)
  readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
  close,1
  readcol,filename,format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,m,pot,skip=2

  r = sqrt(x^2+y^2+z^2)

  if (keyword_set(length)) then begin
     new_rmax = 0.d0
     print,'What is the new rmax?'
     read,new_rmax
     k = new_rmax/max(r)

     x *= k
     y *= k
     z *= k
     
     vx /= sqrt(k)
     vy /= sqrt(k)
     vz /= sqrt(k)
     
     pot /= k

     raniso *= k
     rhonorm /= k^3
  endif

  if (keyword_set(mass)) then begin
     new_mass = 0.d0
     print,'What should the total mass be?'
     read,new_mass
     k = new_mass/total(m)

     m *= k

     vx *= sqrt(k)
     vy *= sqrt(k)
     vz *= sqrt(k)

     pot *= k
     rhonorm *= k
  endif



  openw,1,'scaled_nbody.dat'
  printf,1,npart,tpos,iter,g
  printf,1,format='(f,f,f,g,f,f,f)',alpha,beta,gamma,raniso,rhonorm,rvir
  for i=0L,n_elements(x)-1 do begin
     printf,1,format='(e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13)',$
          x[i],y[i],z[i],vx[i],vy[i],vz[i],m[i],pot[i]
  endfor
  close,1

  virialcheck,'scaled_nbody.dat',/dat  
  if keyword_set(plot) then analyze_nbody,readin='scaled_nbody.dat'

end






