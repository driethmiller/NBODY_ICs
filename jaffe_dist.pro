function Fplus,arg,numpoints
  xarr = dindgen(numpoints)/numpoints*arg
  dx = xarr[1] -xarr[0]
  sum=0
  for i=0L,numpoints-1 do begin
     y = xarr[i]^2 - arg^2
     sum=sum+exp(y)*dx
  endfor
  f = sum
  return,f
end

function Fminus,arg,numpoints
  xarr = dindgen(numpoints)/numpoints*arg
  dx = xarr[1] -xarr[0]
  sum=0
  for i=0L,numpoints-1 do begin
     sum=sum+exp(-xarr[i]^2)*dx
  endfor
  f = exp(arg^2) * sum
  return,f
end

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
;newphi=newphi(reverse(sort(newphi)))                                                                
end



pro jaffe_dist,raniso,fE,q,dump=dump,noplot=noplot
; From Binney & Tremaine's Galactic Dynamics, equation 4-151


print,'Computing theoretical Jaffe distribution function.'

if (n_elements(q) eq 0) then readcol,'distfunc.dat',df,q
eps=q
E=-q
fE = dindgen(n_elements(q))


for i=0L,n_elements(q)-1 do begin

   if i mod 100 eq 0 then print,strcompress(i,/remove_all)+' of '+strcompress(n_elements(q))
   fE[i] = 1.d0/(2*!dpi^3) * (Fminus(sqrt(2*eps[i]),10000) - sqrt(2)*Fminus(sqrt(eps[i]),10000)$
                           -sqrt(2)*(1+1/(2*raniso^2))*Fplus(sqrt(eps[i]),10000)+$
                              (1+1/raniso^2)*Fplus(sqrt(2*eps[i]),10000))
endfor

if not keyword_set(noplot) then plot,q,fE,/ylog,title='Jaffe Distribution Function',$
                                     xtitle='q',ytitle='df'

if keyword_set(dump) then begin
   openw,3,'distfunc.dat'
   for i=0L,n_elements(q)-1 do printf,3,fE[i],q[i]
   close,3
endif

end
