pro do_all_wrapper

nparticles=5000
raniso=1.d10
rmin=1.d-6
rmax=100.d0
totmass=100.d0
a=10.d0
npoints=5000


; PLUMMER checks ******************************************************

openw,5,'PLUMMER_vir_vs_scale.dat'
for i=1,101,10 do begin
   NBODYwrapper,/plummer,x,y,z,vx,vy,vz,mass,rho,nparticles,1.d10,rmin,rmax,totmass,double(i),/skip_anal
   virialcheck,'nbody.dat',percent,/dat
   printf,5,double(i),percent
endfor
close,5

openw,5,'PLUMMER_vir_vs_raniso.dat'
for i=1,1001,10 do begin
   NBODYwrapper,/plummer,x,y,z,vx,vy,vz,mass,rho,nparticles,double(i),rmin,rmax,totmass,a,/skip_anal
   virialcheck,'nbody.dat',percent,/dat
   printf,5,double(i),percent
endfor
close,5

; NFW checks ******************************************************

openw,5,'NFW_vir_vs_scale.dat'
for i=1,101,10 do begin
   NBODYwrapper,/nfw,x,y,z,vx,vy,vz,mass,rho,nparticles,1.d10,rmin,rmax,totmass,double(i),/skip_anal
   virialcheck,'nbody.dat',percent,/dat
   printf,5,double(i),percent
endfor
close,5

openw,5,'NFW_vir_vs_raniso.dat'
for i=1,1001,10 do begin
   NBODYwrapper,/nfw,x,y,z,vx,vy,vz,mass,rho,nparticles,double(i),rmin,rmax,totmass,a,/skip_anal
   virialcheck,'nbody.dat',percent,/dat
   printf,5,double(i),percent
endfor
close,5

; HERNQUIST checks ******************************************************

openw,5,'HERNQUIST_vir_vs_scale.dat'
for i=1,101,10 do begin
   NBODYwrapper,/hernquist,x,y,z,vx,vy,vz,mass,rho,nparticles,1.d10,rmin,rmax,totmass,double(i),/skip_anal
   virialcheck,'nbody.dat',percent,/dat
   printf,5,double(i),percent
endfor
close,5

openw,5,'HERNQUIST_vir_vs_raniso.dat'
for i=1,1001,10 do begin
   NBODYwrapper,/hernquist,x,y,z,vx,vy,vz,mass,rho,nparticles,double(i),rmin,rmax,totmass,a,/skip_anal
   virialcheck,'nbody.dat',percent,/dat
   printf,5,double(i),percent
endfor
close,5



end
