pro newphigrid,phi,newphi,newlogphi

; Regrid the function phi to be equally spaced in logphi between the
; original                              
; max and min values.                                                                                      
npoints=n_elements(phi)

if (phi[0] lt 0) then begin
   print,'PROBLEM: phi[0] < 0 !'
   print,'Cannot take log of negative number!'
   print,'Did you remember to set phi = -potential?'
endif

logqmax=alog(phi[0])
logqmin=alog(phi[npoints-1])
newlogphi=logqmin+findgen(npoints)*(logqmax-logqmin)/double(npoints-1)
newphi=exp(newlogphi)

end


pro distributionfunction_old_butnewer,rho,phi,newlogrho,newlogphi,df,r,raniso

newphigrid,phi,newphi,newlogphi
logphi=alog(phi)
rhoQ = rho * (1 + r^2 / raniso^2) ; see directly below Kaz equation 7.
logrho=alog(rhoQ)
invertfunction,logrho,logphi,newlogphi,newlogrho;,/plot
newrho=exp(newlogrho)
drhodphi=d_by_dr(newphi,newlogphi,newrho)
sortderiv = sort(drhodphi)
drhodphi = drhodphi[sortderiv]
d2rhodphi2=d_by_dr(newphi,newlogphi,drhodphi)


;plot,drhodphi,phi,title='drhodphi,phi',psym=4,/xlog

q = newphi
n = n_elements(newphi)
df = dblarr(n)
logQ=newlogphi
dlogQ=logQ[1]-logQ[0]

; need drhodphi evaluated at psi=0

invertfunction,drhodphi,newphi,0,drhodphi0

print,''
print,'Constructing distribution function...'

for i=1L,n-1 do begin
   if (i mod 100 eq 0) then print,i,' of '+strcompress(n,/remove_all)
   deriv=d2rhodphi2[0:i-1]
   diff=q[i]-newphi[0:i-1]
   for j=1L,i-1 do begin
      df[i]=df[i]+(deriv[j]/sqrt(diff[j])*Q[j] $
                   +deriv[j-1]/sqrt(diff[j-1])*Q[j-1])/2.d0*dlogQ
   endfor
   df[i]=df[i]+(d2rhodphi2[i]+d2rhodphi2[i-1])*sqrt(Q[i]-Q[i-1])
endfor

df = df * 1 / (sqrt(8.d0) * !dpi^2)

; Sometimes the last few points are infinite or NaN
wh = where(finite(df))
for i=0L,n_elements(df)-1 do begin
   if (not finite(df[i])) then df[i] = max(df[wh])
endfor

CHECK:
print,''
print,'Check if distribution function is monotonic.'
is_mono,df,bad

if (bad eq 2) then begin
   print,'Sorting distribution function.'
   sortdf = sort(df)
   df = df[sortdf]
   goto,CHECK
endif

print,'Finished.'
print,''
return


;plot,Q,df

end
