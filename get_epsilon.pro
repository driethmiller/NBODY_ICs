@derivs.pro

pro get_epsilon,infile

if (n_elements(infile) eq 0) then infile='NBODY.sdf'

readsdf,infile,s,nobj,/nbody
getr,s,rwh
radlimit = 2.0

while (radlimit gt 1.0) do begin
   print,'Enter percentage of max radius to check (less than 1):'
   read,radlimit
endwhile

wh = where(rwh lt radlimit*max(rwh),nwh)
x=s[wh].x
y=s[wh].y
z=s[wh].z

r = sqrt(x^2+y^2+z^2)

vx=s[wh].vx
vy=s[wh].vy
vz=s[wh].vz

mass=s[wh].mass
pot=s[wh].pot

nobj = n_elements(x)

print,''
print,'Number of particles: ',nobj


;r = dblarr(3,nobj)
;for i=0,nobj-1 do r[i] = [x[i],y[i],z[i]]

sep = dblarr(nobj,nobj)

; This is HORRIBLY inefficient, and eats computing time for breakfast.
; Fortunately, we're stocked up on fruit loops.

for j=0,nobj-1 do begin
   for k=0,nobj-1 do begin
      if (j ne k) then begin
         delr = [x[j],y[j],z[j]] - [x[k],y[k],z[k]]
         sep[j,k] = sqrt(dot3d(delr,delr))
      endif else sep[j,k] = 1.d10
   endfor
endfor

wh05 = where(sep lt 1.d5,nwh05)
wh04 = where(sep lt 1.d4,nwh04)
wh03 = where(sep lt 1.d3,nwh03)
wh02 = where(sep lt 1.d2,nwh02)
wh01 = where(sep lt 1.d1,nwh01)
wh0 = where(sep lt 1.d0,nwh0)
wh1 = where(sep lt 1.d-1,nwh1)
wh2 = where(sep lt 1.d-2,nwh2)
wh3 = where(sep lt 1.d-3,nwh3)
wh4 = where(sep lt 1.d-4,nwh4)
wh5 = where(sep lt 1.d-5,nwh5)
wh6 = where(sep lt 1.d-6,nwh6)
wh7 = where(sep lt 1.d-7,nwh7)
wh8 = where(sep lt 1.d-8,nwh8)
wh9 = where(sep lt 1.d-9,nwh9)

lt05 = nwh05*1.d0/(nobj*(nobj-1)) * 100 > 0
lt04 = nwh04*1.d0/(nobj*(nobj-1)) * 100 > 0
lt03 = nwh03*1.d0/(nobj*(nobj-1)) * 100 > 0
lt02 = nwh02*1.d0/(nobj*(nobj-1)) * 100 > 0
lt01 = nwh01*1.d0/(nobj*(nobj-1)) * 100 > 0
lt0 = nwh0*1.d0/(nobj*(nobj-1)) * 100 > 0
lt1 = nwh1*1.d0/(nobj*(nobj-1)) * 100 > 0
lt2 = nwh2*1.d0/(nobj*(nobj-1)) * 100 > 0
lt3 = nwh3*1.d0/(nobj*(nobj-1)) * 100 > 0
lt4 = nwh4*1.d0/(nobj*(nobj-1)) * 100 > 0
lt5 = nwh5*1.d0/(nobj*(nobj-1)) * 100 > 0
lt6 = nwh6*1.d0/(nobj*(nobj-1)) * 100 > 0
lt7 = nwh7*1.d0/(nobj*(nobj-1)) * 100 > 0
lt8 = nwh8*1.d0/(nobj*(nobj-1)) * 100 > 0
lt9 = nwh9*1.d0/(nobj*(nobj-1)) * 100 > 0

print,''
print,'% of Pairs with Separation Less Than:'
print,''
print,'1.d5:  ',lt05,'%'
print,'1.d4:  ',lt04,'%'
print,'1.d3:  ',lt03,'%'
print,'1.d2:  ',lt02,'%'
print,'1.d1:  ',lt01,'%'
print,'1.d0:  ',lt0,'%'
print,'1.d-1: ',lt1,'%'
print,'1.d-2: ',lt2,'%'
print,'1.d-3: ',lt3,'%'
print,'1.d-4: ',lt4,'%'
print,'1.d-5: ',lt5,'%'
print,'1.d-6: ',lt6,'%'
print,'1.d-7: ',lt7,'%'
print,'1.d-8: ',lt8,'%'
print,'1.d-9: ',lt8,'%'
print,''

getv,s[wh],v
vmax = max(abs(v))
sig_v = sqrt(total(mass*(v^2))/total(mass))

print,'Enter chosen eps:'
read,eps

dt_max = eps/sig_v

print,'Max dt recommended: ',dt_max

F = simple_deriv(r,pot)
a = F/mass

ave_a = mean(a)
print,'Average acceleration: ',ave_a


;crash
end
