pro CM_wrapper,rad

spawn,'ls nbody.* > tempfilelist'
readcol,'tempfilelist',format='a',filename

wh = where(filename ne 'nbody.dat' and filename ne 'nbody.restart' and filename ne 'nbody.cm')
filename=filename[wh]

CM_adjust,'NBODY.sdf',rad,'NBODY.sdf'

for i=0,n_elements(filename)-1 do begin
   CM_adjust,filename[i],rad,filename[i]
endfor

spawn,'rm tempfilelist'

end



pro get_CM,filename,rad,cmvec,dat=dat

if (keyword_set(dat)) then begin
   openr,1,'nbody.dat'
   readf,1,npart,tpos0,iter0
   readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
   close,1
   readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,m,pot
endif else begin
   readsdf,filename,s,nobj,/nbody
   tpos = sdf_getdouble(filename,'tpos')
   iter = sdf_getdouble(filename,'iter')
   x = s.x
   y = s.y
   z = s.z
   m = s.mass
endelse

; Get approximate CM
r = sqrt(x^2+y^2+z^2)
wh = where(r lt rad)
xcm = total(x[wh]*m[wh])/total(m[wh])
ycm = total(y[wh]*m[wh])/total(m[wh])
zcm = total(z[wh]*m[wh])/total(m[wh])
cmvec = [xcm,ycm,zcm]

; Refine CM estimate.
r = sqrt((x-xcm)^2+(y-ycm)^2+(z-zcm)^2)
wh = where(r lt rad)
xcm = total(x[wh]*m[wh])/total(m[wh])
ycm = total(y[wh]*m[wh])/total(m[wh])
zcm = total(z[wh]*m[wh])/total(m[wh])
cmvec = [xcm,ycm,zcm]
print,''
print,filename+' CM = ',cmvec
print,''
end



pro CM_adjust,filename,rad,sdfname,zero=zero,plot=plot
  
; Retrieve model information and find CM of initial conditions
openr,1,'nbody.dat'
readf,1,npart,tpos0,iter0
readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
close,1
get_CM,'nbody.dat',rad,cmvec0,/dat
readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x0,y0,z0,vx0,vy0,vz0,m0,pot0

if keyword_set(plot) then plot,x0,y0,psym=3,xra=[-10,10],yra=[-10,10]

; Find CM of file of interest
get_CM,filename,rad,cmvec

; Read file of interest
readsdf,filename,s,nobj,/nbody
tpos = sdf_getdouble(filename,'tpos')
iter = sdf_getdouble(filename,'iter')
x = s.x
y = s.y
z = s.z
vx = s.vz
vy = s.vy
vz = s.vz
m = s.mass
pot = s.pot

if keyword_set(plot) then oplot,x,y,psym=3,color='0000FF'x

; Recenter the system's CM to coincide with CM of initial conditions
x = x-cmvec[0]+cmvec0[0]
y = y-cmvec[1]+cmvec0[1]
z = z-cmvec[2]+cmvec0[2]

; If specified, set the system's CM to zero instead of the initial CM.
if keyword_set(zero) then begin
   x = x-cmvec0[0]
   y = y-cmvec0[1]
   z = z-cmvec0[2]
endif

if keyword_set(plot) then oplot,x,y,psym=3,color='00FF00'x

; Check new CM:
r = sqrt(x^2+y^2+z^2)
wh = where(r lt rad)
xcm = total(x[wh]*m[wh])/total(m[wh])
ycm = total(y[wh]*m[wh])/total(m[wh])
zcm = total(z[wh]*m[wh])/total(m[wh])
new_cmvec = [xcm,ycm,zcm]

print,''
print,'Initial Conditions CM: ',cmvec0
print,'Data File CM: ',cmvec
print,'Adjusted CM: ',new_cmvec
print,''

; Now write a new file with adjusted CM positions.

openw,1,'nbody.cm'
printf,1,fix(npart),tpos,fix(iter)
printf,1,alpha,beta,gamma,raniso,rhonorm,rvir
for i=0L,n_elements(x)-1 do begin
   printf,1,format='(e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13,e21.13)',$
          x[i],y[i],z[i],vx[i],vy[i],vz[i],m[i],pot[i]
endfor
close,1

spawn,'$NBODYHOME/make_NBODY_sdf.x nbody.cm '+sdfname

end
