pro removenan

openr,1,'nbody.dat'
num_part=0L
tpos=0.d0
iter=0
readf,1,num_part,tpos,iter,G
readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
close,1

num_part = long(num_part)

readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass,pot,skip=2

print,num_part
print,alpha,beta,gamma,raniso,rhonorm,rvir

r = sqrt(x^2 + y^2 + z^2)

; we need r to be finite, and greater than zero (SPH has problems with r=0)
wh = where(finite(r) and r ne 0,nwh,/L64)

print,nwh,' good particles.'
; Reset num_part to include only the good particles.
num_part = nwh

print,nwh

openw,1,'nbody.dat'
printf,1,num_part,tpos,iter,G
printf,1,format='(f,f,f,g,f,f,f)',alpha,beta,gamma,raniso,rhonorm,rvir
for i=0L,n_elements(r)-1 do begin
   if (finite(r[i]) and r[i] ne 0) then begin
      printf,1,format='(e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13)',$
             x[i],y[i],z[i],vx[i],vy[i],vz[i],mass[i],pot[i]
   endif
endfor
close,1



end
