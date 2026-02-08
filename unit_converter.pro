pro unit_converter,filename,readin=readin

if (keyword_set(readin)) then goto,SKIP

print,'The NBODY initial conditions code creates a .dat file in units of G=1.'
print,'We must convert to physical units in order to run a meaningful simulation.'
print,''
print,'In your physical units, what is G?'
Gphys=0.d0
read,Gphys

print,'How should distance scale?'
print,'Code distance = ?'
read,codeX
print,'Physical distance = ?'
read,physX

print,''
print,'How should time scale?'
print,'Code time = ?'
read,codeT
print,'Physical time = ?'
read,physT

SKIP:
if (keyword_set(readin)) then begin
   readcol,'readin_phys.dat',param
   Gphys = param[0]
   codex = param[1]
   physX = param[2]
   codeT = param[3]
   physT = param[4]
endif

; Calculate the ratio of physMass to codeMass
physMcodeM = Gphys * (physX^3 / codeX^3) * (codeT^2 / physT^2)

openr,1,filename
readf,1,npart
npart=fix(npart)
readf,1,alpha,beta,gamma,raniso,rhonorm
close,1

readcol,filename,format='f,f,f,f,f,f,f,f,f,f',x,y,z,vx,vy,vz,mass,pot,skip=2

r_old = sqrt(x^2 + y^2 + z^2)

x = x * physX / codeX
y = y * physX / codeX
z = z * physX / codeX
vx = vx * physX / codeX * (codeT / physT)
vy = vy * physX / codeX * (codeT / physT)
vz = vz * physX / codeX * (codeT / physT)
mass = physMcodeM * mass

r_new = sqrt(x^2 + y^2 + z^2)

pot_new = pot * Gphys * r_old / r_new

tot_mass = total(mass)
print,'Total mass enclosed = '+strcompress(tot_mass,/remove_all)

openw,1,'nbody_phys.dat'
printf,1,npart
printf,1,alpha,beta,gamma,raniso,rhonorm
for i=0L,n_elements(x)-1 do begin
   printf,1,format='(e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13)',$
          x[i],y[i],z[i],vx[i],vy[i],vz[i],mass[i],pot_new[i]
endfor
close,1

for i=0,20 do begin
   print,x[i],y[i],z[i],vx[i],vy[i],vz[i],' ',mass[i],pot_new[i]
endfor


end
