pro massprofile,r,logr,rho,m_of_r,diverge

diverge=0
; Integrate the radial density profile to get the enclosed-mass profile M(r)
; Assumes uniform grid in log r and power-law density into the center.

; Note that the gamma used here is not the same as the density
; parameter.

dlogr=logr[1]-logr[0]
logrinner=logr[0:1]
logrhoinner=alog(rho[0:1])
loggradient=d_by_dlogr(logrinner,logrhoinner)
loggradient=loggradient[0]
print,'loggradient =',loggradient
if (loggradient le -3.d0) then begin
   print,"Mass profile is divergent in the center."
   diverge=1
endif

if diverge eq 1 then goto,BAILOUT

n=n_elements(r)
m_of_r=dblarr(n)
gamma = loggradient
m_of_r[0]=4.d0*!dpi/(3.d0+gamma)*rho[0]*r[0]^3

for i=1L,n-1 do begin
	m_of_r[i]=m_of_r[i-1]+2.*!dpi*(rho[i-1]*r[i-1]^3+rho[i]*r[i]^3)*dlogr
        if (finite(m_of_r[i]) ne 1) then crash
endfor

openw,7,'massprofile.dat'
for i=0L,n_elements(r)-1 do begin
   printf,7,r[i],m_of_r[i]
endfor
close,7

BAILOUT:
end

pro hypermass,r,mofr,alpha,beta,gamma,rhonorm
; Compute the mass distribution using a hypergeometric function
; NOT AS ACCURATE AS THE MASSPROFILE FUNCTION ABOVE!!!

alpha=double(alpha)
beta=double(beta)
gamma=double(gamma)

mofr = dblarr(n_elements(r))

A = (3.d0-gamma)/alpha
B = (beta-gamma)/alpha
C = (alpha-gamma+3.d0)/alpha
X = -r^(alpha)
n = 99999
dx = abs(max(X+0.5)-min(X-0.5))/n

make_hypergeom_basic,'hypermass.dat',A,B,C,min(X)-0.5,dx,n,hypX,hypF

for i=0L,n_elements(r)-1 do begin
   if (i mod 100 eq 0) then print,i,' of '+strcompress(n_elements(r)-1,/remove_all)
   ;print,i,r[i],-r[i]^(alpha),max(hypX),min(hypX)
   invertfunction_old,hypF,hypX,X[i],F
   mofr[i] = 4*!dpi*rhonorm*r[i]^(3-gamma)/(3-gamma)*F
endfor

mofr = smooth(mofr,10,/nan,/edge_truncate)

end

pro densityprofile,alpha,beta,gamma,rhonorm,rvir,r,rho,c,rdecay

; Calculate a radial density profile rho(r) on a grid given by r (which is
; set up by radialgrid.pro). The model density profile has the form
; 
;   rho(r) = rhonorm / { (r/a)^gamma [1 + (r/a)^alpha]^((beta-gamma)/alpha) }
;
; The scale length a is defined to be 1, so this is the length unit.
; Concentration is the ratio r_virial/a. Beyond r=r_virial, the density is
; taken to drop off exponentially with a scale length rdecay.
; **********************
; Let's try an experiment.  Instead of forcing a=1, let's read in a.
; Also, let's read in rvir instead of concentration and rdecay.
;
; Actually, no, that's a bad idea.  We'll keep a=1.

alpha=float(alpha)
beta=float(beta)
gamma=float(gamma)

rho = r
c = rvir
rdecay = 2.d0*rvir

wh=where(r le rvir)
rr=r[wh]
rho[wh]=rhonorm/(rr^gamma*(1.d0+rr^alpha)^((beta-gamma)/alpha))
;rho[wh]=rhonorm/((rr/a)^gamma*(1.d0+(rr/a)^alpha)^((beta-gamma)/alpha))

wh=where(r gt rvir,nwh)
if (nwh gt 0) then begin
	rr=r[wh]
	epsilon=(-gamma-beta*c^alpha)/(1.d0+c^alpha)+(rvir/rdecay)
	rho[wh]=rhonorm/(c^gamma*(1.d0+c^alpha)^((beta-gamma)/alpha))$
		*(rr/rvir)^epsilon*exp(-(rr-rvir)/rdecay)
endif

for i=0L,n_elements(rho)-1 do if (finite(rho[i]) ne 1) then print,rho[i]

wh0 = where(rho eq 0,nwh0)
wh_nonzero = where(rho gt 0)
if nwh0 gt 0 then rho[wh0] = min(rho[wh_nonzero])

openw,1,'densprofile.dat'
printf,1,alpha,beta,gamma,rhonorm,rvir,rdecay
for i=0L,n_elements(r)-1 do printf,1,r[i],rho[i]
close,1

end
