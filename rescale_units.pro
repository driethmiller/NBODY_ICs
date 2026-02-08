pro rescale_units,filename,mass=mass,length=length,time=time,grav=grav,cgs=cgs,plot=plot

  ; This routine will scale the UNITS ONLY of an Nbody IC's dump.
  ; See Dave's notebook page 124.

  if n_elements(filename) eq 0 then filename = 'nbody.dat'

  openr,1,filename
  readf,1,npart,tpos,iter,g
  npart = long(npart)
  iter = long(iter)
  readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
  close,1
  readcol,filename,format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,m,pot,skip=2

  a = 1.d0
  k = 0.d0
  if (keyword_set(length)) then begin
     print,'What is L_new / L_old ?'
     read,k

     x /= k
     y /= k
     z /= k
     a /= k
     vx /= k
     vy /= k
     vz /= k
     g /= k^3
     pot /= k^2
     rvir /= k
     rhonorm *= k^3
  endif

  k = 0.d0
  if (keyword_set(mass)) then begin
     print,'What is m_new / m_old ?'
     read,k
     
     m /= k
     g *= k
     rhonorm /= k

  endif

  k = 0.d0
  if (keyword_set(time)) then begin
     print,'What is t_new / t_old ?'
     read,k     

     vx *= k
     vy *= k
     vz *= k
     g *= k^2
     pot *= k^2

  endif


  gnew = 0.d0
  if (keyword_set(grav) or keyword_set(cgs)) then begin
     if (keyword_set(cgs)) then begin
        gnew=6.673d-8
     endif else begin
        print,'What is the new G ?'
        read,gnew
     endelse

     ; Specifying the new grav constant will be akin to rescaling the length.

     k = double((gnew/g)^(1./3.))
     g = gnew
     x /= k
     y /= k
     z /= k
     a /= k
     vx /= k
     vy /= k
     vz /= k
     pot /= k^2
     rhonorm *= k^3
     rvir /= k
  endif

  if (not keyword_set(grav) and $
      not keyword_set(length) and $
      not keyword_set(mass) and $
      not keyword_set(time) and $
      not keyword_set(cgs)) then begin
     print,'Must choose to rescale by length, mass, or by grav constant!'
     stop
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
  if keyword_set(plot) then  analyze_nbody,readin='scaled_nbody.dat'
  print,'Please multiply smoothing length epsilon by: ',a
end
  
