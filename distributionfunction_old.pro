pro newphigrid,phi,newphi,newlogphi

; Regrid the function phi to be equally spaced in logphi between the original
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



pro distributionfunction,rho,phi,newlogrho,newlogphi,df

; Calculate the phase space distribution f(Q) for an Ossipkov-Merrit type
; model, given the "auxilliary density finction" rho(phi), where phi is
; the negative of the classical potential. Output is the DF, as well as
; newlogphi = log(Q) and newlogrho tabulated on an equally spaced logarithmic
; grid of Q (or phi) values.

; First make new logarithmic grid of phi values, which will also be the grid of
; Q values. Get rho(phi) and its derivatives.

newphigrid,phi,newphi,newlogphi
logphi=alog(phi)
logrho=alog(rho)
invertfunction,logrho,logphi,newlogphi,newlogrho;,/plot
newrho=exp(newlogrho)
drhodphi=d_by_dr(newphi,newlogphi,newrho)
d2rhodphi2=d_by_dr(newphi,newlogphi,drhodphi)

; Do the Eddington integral to get f(Q); assume f(Q) goes linearly to zero
; at Q=0.

; NOTE: df is the distribution function f(Q), not the differential of f.

Q=newphi
n=n_elements(Q)
df=dblarr(n)
logQ=newlogphi
dlogQ=logQ[1]-logQ[0]

print,''
print,'Constructing distribution function...'
for i=1L,n-1 do begin
	deriv=d2rhodphi2[0:i-1]
	diff=q[i]-newphi[0:i-1]
	for j=1L,i-1 do begin
		df[i]=df[i]+(deriv[j]/sqrt(diff[j])*Q[j] $
			+deriv[j-1]/sqrt(diff[j-1])*Q[j-1])/2.d0*dlogQ
	endfor
	df[i]=df[i]+(d2rhodphi2[i]+d2rhodphi2[i-1])*sqrt(Q[i]-Q[i-1])
endfor
df=df/sqrt(8.d0)/!dpi^2

low = min(df)

if (low lt 0) then print,'AHHHHHHHH DF LESS THAN ZERO!!!!!!'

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
end
