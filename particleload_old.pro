pro particleload_old,r,logr,mofr,phi,q,df,nparticles,raniso,x,y,z,vx,vy,vz,mass

; Create an N-body realization of the spherical system specified by the radial
; grid r, logr, the mass profile mofr, the potential phi, and the distribution
; function df tabulated on the grid q of values Q = E - L^2/2r_a. E is the
; binding energy, L is the angular momentum, and r_a is the anisotropy radius
; (raniso).

; First space particles uniformly in enclosed mass to obtain radii.
; Assume equal mass per particle. Mass normalization matches the set of units
; defined by the choice of rhonorm and the definitions G = a = 1.

nr=n_elements(r)
newm=(dindgen(nparticles)+1.d0)/double(nparticles)*mofr[nr-1]
invertfunction_old,logr,mofr,newm,newlogr
newr=exp(newlogr)
logphi=alog(phi)
invertfunction_old,logphi,mofr,newm,newlogphi
newphi=exp(newlogphi)

; Choose angular position randomly

costheta=randomu(seed,nparticles)*2.d0-1.d0
phi=2.d0*!dpi*randomu(seed,nparticles)
sintheta=sqrt(1.d0-costheta^2)
x=newr*sintheta*cos(phi)
y=newr*sintheta*sin(phi)
z=newr*costheta

; Loop through particles to assign velocities, according to DF.

vx=dblarr(nparticles)
vy=dblarr(nparticles)
vz=dblarr(nparticles)
mass=dblarr(nparticles)+mofr(nr-1)/double(nparticles)
logdf=alog(df)
for i=0L,nparticles-1 do begin

   if ((i mod 1000) eq 0) then print, i

   phi0=newphi[i]		; the potential at this location
   vmax=sqrt(2.d0*phi0)

   if (phi0 eq q[0]) then begin ; band-aid for the least-bound particle
      print,"Particle is weakly bound to system:"
      print,"phi0 = ",phi0,"   q[0] = ",q[0],"   diff = ",abs(phi0-q[0])
      vx[i]=sqrt(phi0/3.d0)
      vy[i]=sqrt(phi0/3.d0)
      vz[i]=sqrt(phi0/3.d0)
   endif else begin

      done=0

      while (done eq 0) do begin
         vvx=(randomu(seed,1)*2.d0-1.d0)*vmax
         vvy=(randomu(seed,1)*2.d0-1.d0)*vmax
         vvz=(randomu(seed,1)*2.d0-1.d0)*vmax

         bindingenergy=phi0-(vvx^2+vvy^2+vvz^2)/2.d0

         angularmomentum2=(x[i]*vvy-y[i]*vvx)^2+(z[i]*vvx-x[i]*vvz)^2 $
		+(y[i]*vvz-z[i]*vvy)^2

         testq=[bindingenergy-angularmomentum2/(2.d0*raniso^2),phi0]

         if (testq[0] ge q[0]) then begin
;           print,testq
            invertfunction_old,logdf,q,testq,logtestdf
            testdf=exp(logtestdf)
            w=randomu(seed,1)
            w=w[0]
            if (w le testdf[0]/testdf[1]) then begin
               vx[i]=vvx
               vy[i]=vvy
               vz[i]=vvz
               done=1
            endif
         endif
      endwhile
   endelse
endfor

; Recenter the velocity distribution to guarantee zero total linear momentum

vx=vx-total(mass*vx)/total(mass)
vy=vy-total(mass*vy)/total(mass)
vz=vz-total(mass*vz)/total(mass)

end
