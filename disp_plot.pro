pro disp_plot,filename

; Plot the CM-corrected potential and velocity dispersion of a given data dump,
; along with that of the initial configurations.
;
; The program plot_SPH_pot.pro is made obsolete by this program.

rad=50

openr,1,'nbody.dat'
readf,1,npart,tpos0,iter0
readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
close,1
readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x0,y0,z0,vx0,vy0,vz0,m0,pot0
r0 = sqrt(x0^2+y0^2+z0^2)
get_CM,'nbody.dat',rad,cmvec0,/dat

get_CM,filename,rad,cmvec
readsdf,filename,s,nobj,/nbody
tpos = sdf_getdouble(filename,'tpos')
iter = sdf_getdouble(filename,'iter')
x = s.x-cmvec[0]+cmvec0[0]
y = s.y-cmvec[1]+cmvec0[1]
z = s.z-cmvec[2]+cmvec0[2]
vx = s.vx
vy = s.vy
vz = s.vz
m = s.mass
pot = s.pot
r = sqrt(x^2+y^2+z^2)

readcol,'ctl_nbody.ctl',format='a,a,a,a',type,val,junk,number,/silent
wh1 = where(val eq 'epsilon',nwh1)
if (nwh1 ne -1) then eps = number[wh1]
wh2 = where(val eq 'dt',nwh2)
if (nwh2 ne -1) then dt = number[wh2]

n=n_elements(r)

vr0=dblarr(n)
vr=dblarr(n)
vt0=dblarr(n)
vt=dblarr(n)

for i=0L,n-1 do begin
   rhat0=[x0[i],y0[i],z0[i]]/r0[i]
   v0 = [vx0[i],vy0[i],vz0[i]]
   vr0[i]=dot3d(v0,rhat0)
   vt0[i]=sqrt(dot3d(v0,v0)-vr0[i]^2)

   rhat=[x[i],y[i],z[i]]/r[i]
   ;rvec=[x[i],y[i],z[i]]
   ;rhat = rvec / sqrt(dot3d(rvec,rvec))

   v = [vx[i],vy[i],vz[i]]
   vr[i]=dot3d(v,rhat)
   vt[i]=sqrt(dot3d(v,v)-vr[i]^2)
endfor

nbins=12
nperbin=n/nbins

sortr0=sort(r0)
r0 = r0[sortr0]
vr0 = vr0[sortr0]
vt0 = vt0[sortr0]
m0 = m0[sortr0]
sigr0 = dblarr(nbins)
sigt0 = dblarr(nbins)
aver0 = dblarr(nbins)

sortr=sort(r)
r = r[sortr]
vr = vr[sortr]
vt = vt[sortr]
m = m[sortr]
pot = pot[sortr]
sigr = dblarr(nbins)
sigt = dblarr(nbins)
aver = dblarr(nbins)
errr = dblarr(nbins)
errt = dblarr(nbins)

window,0,xsi=900,ysi=600
plot,r0,pot0,title='Potential',xtitle='r',ytitle='potential',/xlog,charsize=1.5
oplot,r0,pot0,color='00FF00'x
oplot,r,pot,psym=3,color='0FC0FC'x
XYOutS,.7,.19,/normal,'Green = Initial Conditions',color='00FF00'x,charsize=1.5
XYOutS,.7,.15,/normal,'Gold = '+filename,color='0FC0FC'x,charsize=1.5
XYOutS,.15,.8,/normal,'r_aniso = '+strcompress(raniso,/remove_all),charsize=1.5
XYOutS,.15,.77,/normal,'dt = '+dt,charsize=1.5
XYOutS,.15,.74,/normal,'epsilon = '+eps,charsize=1.5
XYOutS,.15,.71,/normal,'time range = '+strcompress(tpos,/remove_all),charsize=1.5


window,1,xsi=1200,ysi=600
for k=0L,nbins-1 do begin
   index=indgen(fix(nperbin))+k*nperbin

   aver[k]=mean(r[index])
   aver0[k]=mean(r0[index])

   sigr0[k]=sqrt(total(m0[index]*(vr0[index]^2))/total(m0[index]))
   sigt0[k]=sqrt(total(m0[index]*(vt0[index]^2))/total(m0[index]))

   sigr[k]=sqrt(total(m[index]*(vr[index]^2))/total(m[index]))
   sigt[k]=sqrt(total(m[index]*(vt[index]^2))/total(m[index]))
   
   errr[k]=sigr[k]/sqrt(nperbin)
   errt[k]=sigt[k]/sqrt(nperbin)
endfor

sigma = string('!4r'+'!3')
!p.multi = [0,2,1]
plot,aver0,sigr0,/xlog,psym=4,xra=[1.d-1,1.d2],title='Radial Velocity Dispersion',$
     xtitle='r',ytitle=sigma+' r',charsize=1.5

oplot,aver0,sigr0,psym=-4,color='00FF00'x
oplot,aver,sigr,psym=4,color='0FC0FC'x
errplot,aver,sigr-errr,sigr+errr,color='0FC0FC'x

plot,aver0,sigt0,/xlog,psym=4,xra=[1.d-1,1.d2],title='Tangential Velocity Dispersion',$
     xtitle='r',ytitle=sigma+' t',charsize=1.5

oplot,aver0,sigt0,psym=-4,color='00FF00'x
oplot,aver,sigt,psym=4,color='0FC0FC'x
errplot,aver,sigt-errt,sigt+errt,color='0FC0FC'x
!p.multi = [0,1,1]

XYOutS,.1,.19,/normal,'Green = Initial Conditions',color='00FF00'x,charsize=1.5
XYOutS,.1,.15,/normal,'Gold = '+filename,$
       color='0FC0FC'x,charsize=1.5

XYOutS,.3,.85,/normal,'r_aniso = '+strcompress(raniso,/remove_all),charsize=1.5
XYOutS,.3,.82,/normal,'dt = '+dt,charsize=1.5
XYOutS,.3,.79,/normal,'epsilon = '+eps,charsize=1.5
XYOutS,.3,.76,/normal,'time range = '+strcompress(tpos,/remove_all),charsize=1.5


end






