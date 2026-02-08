pro virialcheck,filename,percent,dat=dat,gadget=gadget

if (keyword_set(dat)) then begin
   if (n_elements(filename) eq 0) then begin
      openr,1,'nbody.dat'
   endif else openr,1,filename
   readf,1,npart,tpos,iter,G
   readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
   close,1
   readcol,filename,format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,mass,pot,skip=2

   PE = 0.5d0 * total(mass * pot)
   KE = total( 0.5d0 * mass * (vx^2 + vy^2 + vz^2))
   VIR = 2.d0*KE + PE
endif else if keyword_set(gadget) then begin
   read_gadget,filename,s0,s1,s2,s3,s4,s5,tpos,iter,/snap2
   s = s1
   PE = 0.5d0 *total(s.mass * s.pot)
   KE = total(0.5d0  * s.mass * (s.vx^2 + s.vy^2 + s.vz^2))
   VIR = 2.d0 *KE + PE
endif else begin
   if (n_elements(filename) eq 0) then filename='NBODY.sdf'
   readsdf,filename,s,nobj,/nbody
   PE = 0.5d0 *total(s.mass * s.pot)
   KE = total(0.5d0  * s.mass * (s.vx^2 + s.vy^2 + s.vz^2))
   VIR = 2.d0 *KE + PE
endelse

percent = (1 - abs(VIR) / (abs(KE) + abs(PE))) * 100

print,''
print,'Kinetic Energy = ',KE
print,'Potential Energy = ',PE
print,'Virial Sum = ',VIR
print,'Total Energy = ',KE+PE
print,'2T/W = ',2*KE / (-PE)
print,'System is in %'+strcompress(percent,/remove_all)+' virial equilibrium.'
print,''

FINISH:
end
