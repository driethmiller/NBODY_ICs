pro density,x,y,z,mass

; Plot the density distribution of the N-body system.

; Plot grid is hardwired - change if necessary.

nr=20
logr=(findgen(nr)+1.d0)/double(nr)*4.d0-1.8d0
redge=10.d0^logr
rcenter=10.d0^((findgen(nr-1)+1.5d0)/double(nr)*4.d0-1.8d0)
rho=dblarr(nr-1)

r=sqrt(x^2+y^2+z^2)
for i=0L,nr-2 do begin
	wh=where(r ge redge[i] and r lt redge[i+1],nwh)
	rho[i]=total(mass[wh])/(4.d0/3.d0*!dpi*(redge[i+1]^3-redge[i]^3))
endfor

plot_oo,rcenter,rho,psym=-4,xsty=3,ysty=3

end
