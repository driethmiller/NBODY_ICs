function d_by_dlogr,logr,func

; Calculate the logarithmic derivative df/dlogr of the function ('func')
; f(r). Arguments are the grid of logr values (which must be equally spaced)
; and the function on the same grid. Note that "log" refers to base e log.

n=n_elements(logr)
templogr=dblarr(n+2)
templogr[1:n]=logr
tempfunc=dblarr(n+2)
tempfunc[1:n]=func

; Linearly extrapolate the function (in logr) one point past the grid ends in
; order to do the finite differences.

dlogr=logr[1]-logr[0]
templogr[0]=templogr[1]-dlogr
tempfunc[0]=2.d0*tempfunc[1]-tempfunc[2]

dlogr=logr[n-1]-logr[n-2]
templogr[n+1]=templogr[n]+dlogr
tempfunc[n+1]=2.d0*tempfunc[n]-tempfunc[n-1]


deriv=(shift(tempfunc,1)-shift(tempfunc,-1)) $
	 /(shift(templogr,1)-shift(templogr,-1))

return,deriv[1:n]
end



function d_by_dr,r,logr,func

; Calculate the ordinary derivative df/dr of f(r) on the equally-spaced
; logarithmic grid of r values given by logr. r is the corresponding grid
; of r values.

return,d_by_dlogr(logr,func)/r
end



pro radialgrid,rmin,rmax,npoints,r,logr

; Establish a radial grid, equally spaced in log r between rmin and rmax,
; having npoints points.

logrmin=alog(double(rmin))
logrmax=alog(double(rmax))
logr=logrmin+dindgen(npoints)*(logrmax-logrmin)/double(npoints-1)
r=exp(logr)

end
