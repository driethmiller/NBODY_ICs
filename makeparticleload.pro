pro makeparticleload,alpha,beta,gamma,raniso,nparticles,x,y,z,vx,vy,vz,mass,q,df

; Create an N-body relization of a spherical model. See other routines for
; meanings of the parameters.

alpha=double(alpha)
beta=double(beta)
gamma=double(gamma)

; The following parameters are currently hardwired for convenience but the
; user may have to change them depending on needs.

concentration=15.d0
rdecay=concentration
rmin=1.d-6
rmax=concentration+3.d0*rdecay
npoints=10001
rhonorm=1.d0


	print,'RADIAL GRID'
radialgrid,rmin,rmax,npoints,r,logr
	print,'DENSITY PROFILE'
densityprofile,alpha,beta,gamma,rhonorm,concentration,rdecay,r,rho
	print,'MASS PROFILE'
massprofile,r,logr,rho,mofr
	print,'POTENTIAL'
potential,r,logr,mofr,potential
phi=-potential
	print,'DISTRIBUTION FUNCTION'
distributionfunction,rho,phi,newlogrho,newlogphi,df
q=exp(newlogphi)
	print,'PARTICLE LOAD'
particleload,r,logr,mofr,phi,q,df,nparticles,raniso,x,y,z,vx,vy,vz,mass

end

