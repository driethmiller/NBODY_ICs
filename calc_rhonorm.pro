pro calc_rhonorm,alpha,beta,gamma,totmass,rmax,rhonorm,test=test,wtf=wtf

alpha=double(alpha)
beta=double(beta)
gamma=double(gamma)

npoints=10000

rmin=1.d-10
logrmin=alog(rmin)
logrmax=alog(rmax)
logr = dindgen(npoints)/(npoints-1) * (logrmax-logrmin) + logrmin
r=exp(logr)
dlogr = logr[1]-logr[0]

integral=0.d0
for i=0L,n_elements(r)-1 do begin
   integral = integral + 4*!dpi*r[i]^3*dlogr / $
              ((r[i])^gamma*(1.d0+(r[i])^alpha)^((beta-gamma)/alpha))
endfor

rhonorm = totmass/integral
print,''
print,'Rhonorm by logarithic integration:',rhonorm

; ****************************************************************************
;If requested, check how well a linear integration compares with our
;logarithmic integration

if (keyword_set(test)) then begin
   tiny = 1.d-12
   rtest = dindgen(npoints)/(npoints-1) * rmax + tiny
   drtest = rmax / double(npoints)
   
   integraltest=0.d0
   for i = 0L,n_elements(r)-1 do begin
      integraltest = integraltest + 4*!pi*rtest[i]^2*drtest / $
                     ((rtest[i])^gamma*(1.d0+(rtest[i])^alpha)^((beta-gamma)/alpha))
   endfor
   
   rhonormtest = totmass/integraltest
   
   print,'integraltest =',integraltest
   print,'Rhonorm by linear integration: '+strcompress(rhonormtest,/remove_all)
   print,''
   
   print,'Using rhonorm = '+strcompress(rhonorm,/remove_all)
endif
; ***************************************************************************

print,''
print,'Check:'

rho = rhonorm / ((r)^gamma*(1.d0+(r)^alpha)^((beta-gamma)/alpha))
M=0.d0
for i = 0L,n_elements(r)-1 do begin
   M = M + rho[i] * 4 * !pi * r[i]^3 * dlogr
endfor

print,'Total Mass = '+strcompress(M,/remove_all)
print,''

if (keyword_set(wtf)) then begin
   print,'3/(4 pi) =',3./(4*!dpi)
   print,'integral =',integral
endif

end
