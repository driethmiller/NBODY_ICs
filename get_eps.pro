pro get_eps,eps0

  filename = 'nbody.dat'
  openr,1,filename
  readf,1,npart,tpos,iter,G
  npart = long(npart)
  iter = long(iter)
  readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
  close,1
  readcol,filename,format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,m,pot,skip=2
  r = sqrt(x^2+y^2+z^2)
  sortr = sort(r)
  r = r[sortr]
  m = m[sortr]
  pot = pot[sortr]

  logr = alog10(r)
  newlogr = dindgen(1000)/999. * max(logr)
  newr = 10.d0^(newlogr)
  invertfunction,pot,r,newr,newpot
  newm = total(m)/1000.

  mofr = dblarr(n_elements(r))
  mofr[0] = newm
  for i=1L,n_elements(newr)-1 do begin
     mofr[i] = mofr[i-1] + newm
  endfor

  ;Initial guess for epsilon:
  ;eps0 = 10.d0

  pot_fit = -G * mofr / (sqrt(newr^2+eps0^2))

  denom = variance(newpot - pot_fit)
  chisq =  1.d0/denom * total( (newpot - pot_fit)^2 )

  print,'chisq = ',chisq

  plot,newr,newpot
  oplot,newr,pot_fit,color='0000FF'x


end
