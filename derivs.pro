function simple_deriv,x,y
; FOR TESTING PURPOSES ONLY!  THIS FUNCTION IS TOO CRUDE TO USE
; REGULARLY IN THE CODE!

n = n_elements(x)

xx = dblarr(n+2)
yy = dblarr(n+2)

xx[1:n] = x
yy[1:n] = y

dx = xx-shift(xx,-1)
dy = yy-shift(yy,-1)

dx = dx[1:n]
dy = dy[1:n]

dydx = dy/dx
;plot,x,dydx,title='Simple
;Derivative',xtitle='x',ytitle='dy/dx',charsize=1.5                                

return,dydx
end


pro test_derivs,psi,rhoQ,deriv1,deriv2
 ; This program is kind of a "wonder what happens if..." and is also 
 ; too crude to be used regularly in the code.

  deriv1 = simple_deriv(psi,rhoQ)
  deriv1 = smooth(deriv1,10,/nan,/edge_truncate)

  deriv2 = simple_deriv(psi,deriv1)
  deriv2 = smooth(deriv2,10,/nan,/edge_truncate)

end



pro derivs,alpha,beta,gam,rvir,raniso,r,mofr,rhonorm,c,rdecay,rhoQ,deriv1,deriv2,phi,plot=plot

alpha=double(alpha)
beta=double(beta)
gam=double(gam)

r = r * 1.d0

n = n_elements(r)

dpQdr1 = dblarr(n_elements(r)) ;first derivative of rhoQ
dpQdr2 = dblarr(n_elements(r)) ;second derivarive of rhoQ

A = (gam-beta)/alpha
B = -A
eps = (-gam-beta*c^alpha)/(a+c^alpha) + rvir/rdecay
D = c^gam * (1+c^alpha)^((beta-gam)/alpha)

fac1 = (1 + r^2 / raniso^2)
fac2 = (1 + r^alpha)


for i=0,n_elements(r)-1 do begin
   
   if (r[i] le rvir) then begin
      dpQdr1[i] = 1.d0*rhonorm * (-gam*r[i]^(-gam-1)*fac2[i]^A*fac1[i] $
                          + A*alpha*fac2[i]^(A-1)*fac1[i]*r[i]^(alpha-gam-1) $
                          + 2/raniso^2 * fac2[i]^A *r[i]^(1-gam))

      dpQdr2[i] = 1.d0*rhonorm * (-gam*((-gam-1)*r[i]^(-gam-2)*fac2[i]^A*fac1[i] $
                                     +A*alpha*r[i]^(alpha-gam-2)*fac2[i]^(A-1)*fac1[i] $
                                     +2/raniso^2*r[i]^(-gam)*fac2[i]^A) $
                             +A*alpha*((A-1)*fac2[i]^(A-2)*alpha*r[i]^(2*alpha-gam-2)*fac1[i] $
                                     +(alpha-gam-1)*r[i]^(alpha-gam-2)*fac2[i]^(A-1)*fac1[i] $
                                     +fac2[i]^(A-1)*2/raniso^2*r[i]^(alpha-gam)) $
                             +2/raniso^2*(A*alpha*fac2[i]^(A-1)*r[i]^(alpha-gam) $
                                        + fac2[i]^A*(1-gam)*r[i]^(-gam)))

   endif else begin
      dpQdr1[i] = rhonorm/D*exp((rvir-r[i])/rdecay)*(eps/rvir*(r[i]/rvir)^(eps-1)-1/rdecay*(r[i]/rvir)^eps)
      dpQdr2[i] = -1/rdecay*dpQdr1[i] + rhonorm/D*exp((rvir-r[i])/rdecay)*( $
                   eps*(eps-1)/rvir^2*(r[i]/rvir)^(eps-2) - eps/(rvir*rdecay)*(r[i]/rvir)^(eps-1))
   endelse
endfor

; NOT REALLY USED, BUT LET'S COMPUTE IT ANYWAY ********
rho = rhoQ / (1+r^2/raniso^2)
drhodr = rhonorm*(-gam*r^(-gam-1)*(1+r^alpha)^(-B)-r^(-gam)*B*(1+r^alpha)^(-B-1)*alpha*r^(alpha-1))

dMdr = rho * 4 * !dpi * r^2
d2Mdr2 = drhodr * 4* !dpi * r^2 + rho * 8*!dpi*r
; ****************************************************

psi = phi
dpsidr = -mofr/r^2
dpsidr2 = -4*!dpi*rho-2./r*dpsidr

deriv1 = dpQdr1 / dpsidr
deriv2 = (dpQdr2/dpsidr - dpQdr1 / dpsidr^2 * dpsidr2)/dpsidr

dpsitest1 = simple_deriv(r,psi)
dpsitest2 = simple_deriv(r,dpsidr)

; ********** dpsidr as HYPERGEOMETRIC SERIES test! ******
max_iter=20
sum=dblarr(n_elements(r))
AA = (3.-gam)/alpha
BB = (beta-gam)/alpha
CC = (3-gam)/alpha + 1.d0

for j=0,n_elements(r)-1 do begin
   sum[j]=0.d0
   for i=0,max_iter do begin
      coef=GAMMA(AA+i+1)*GAMMA(BB+i+1)*GAMMA(CC) / ( GAMMA(AA)*GAMMA(BB)*GAMMA(CC+i+1)*factorial(i) *(-1)^i)
      sum[j] = sum[j] + coef*r[i]^(i*alpha+1-gam)

   endfor
   ;print,sum[j]
endfor
hyper_dpsidr = -4*!dpi*rhonorm / (3-gam)*(r^(1-gam) + sum)
; *********************************************************

drhotest1 = simple_deriv(r,rhoQ)
drhotest2 = simple_deriv(r,dpQdr1)

derivtest1 = simple_deriv(phi,rhoQ)
derivtest2 = simple_deriv(phi,deriv1)

if (keyword_set(plot)) then begin
   window,xsi=1500,ysi=1000
   !p.multi=[0,3,3]
   plot,r,rhoQ,/xlog,charsize=3,title='rhoQ of r'
   plot,r,psi,/xlog,charsize=3,title='psi of r'
   plot,phi,rhoQ,/xlog,charsize=3,title='rhoQ of psi'

   plot,r,dpQdr1,/xlog,charsize=3,title='drhoQdr of r'
   oplot,r,drhotest1,color='0000FF'x
   plot,r,dpsidr,/xlog,charsize=3,title='dpsidr of r'
   oplot,r,dpsitest1,color='0000FF'x
   plot,phi,deriv1,/xlog,charsize=3,title='drhoQdpsi of psi'
   oplot,phi,derivtest1,color='0000FF'x

   plot,r,dpQdr2,/xlog,charsize=3,title='d2rhoQdr2 of r'
   oplot,r,drhotest2,color='0000FF'x
   plot,r,dpsidr2,/xlog,charsize=3,title='d2psidr2 of r'
   oplot,r,dpsitest2,color='0000FF'x
   plot,phi,deriv2,/xlog,charsize=3,title='d2rhoQdpsi2 of psi'
   oplot,phi,derivtest2,color='0000FF'x
   !p.multi=[0,1,1]

   n = n_elements(r)
   print,''
   print,'Last 3 r:',r[n-3:n-1]
   print,'Last 3 dpQdr:',dpQdr1[n-3:n-1]
   print,'Last 3 dpQdr2:',dpQdr2[n-3:n-1]
   print,'Last 3 dpsidr:',dpsidr[n-3:n-1]
   print,'Last 3 dpsidr2:',dpsidr2[n-3:n-1]
   print,'Last 3 deriv1:',deriv1[n-3:n-1]
   print,'Last 3 deriv2:',deriv2[n-3:n-1]
   print,''
endif

;crash
end






