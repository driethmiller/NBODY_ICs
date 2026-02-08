pro write_potential

readcol,'potential.dat',r,potential

openr,1,'nbody.dat'
readf,1,npart,tpos,iter,G
npart = long(npart)
iter = long(iter)
readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
close,1
readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass,pot_fake,skip=2

r_real = sqrt(x^2+y^2+z^2)

invertfunction,potential,r,r_real,pot_real

openw,1,'nbody.dat'
printf,1,npart,tpos,iter,G
printf,1,format='(f,f,f,g,f,f,f)',alpha,beta,gamma,raniso,rhonorm,rvir
for i=0L,n_elements(x)-1 do begin
   printf,1,format='(e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13)',$
          x[i],y[i],z[i],vx[i],vy[i],vz[i],mass[i],pot_real[i]
endfor
close,1

end
