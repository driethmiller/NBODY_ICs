pro dispersion,x,y,z,vx,vy,vz,mass

; Plot the radial, tangential, and total velocity dispersion for a spherical
; N-body model.

; Plot grid is hardwired - change if necessary

colors,red,pink,gold,yellow,mint,green,bluegreen,cyan,superblue,blue,indigo,lavender,magenta,purple

nr=20
logr=(findgen(nr)+1.d0)/double(nr)*4.d0-1.8d0
redge=10.d0^logr
rcenter=10.d0^((findgen(nr-1)+1.5d0)/double(nr)*4.d0-1.8d0)
sigmar=dblarr(nr-1)
sigmat=dblarr(nr-1)

r=sqrt(x^2+y^2+z^2)
np=n_elements(r)
vradial=dblarr(np)
vtangential=dblarr(np)
for i=0L,np-1 do begin
	rhat=[x[i],y[i],z[i]]/r[i]
	vradial[i]=total([vx[i],vy[i],vz[i]]*rhat)
	vtangential[i]=sqrt(vx[i]^2+vy[i]^2+vz[i]^2-vradial[i]^2)
endfor
for i=0L,nr-2 do begin
	wh=where(r ge redge[i] and r lt redge[i+1],nwh)
	sigmar[i]=sqrt(total(mass[wh]*(vradial[wh]^2)) $
		/total(mass[wh]))
	sigmat[i]=sqrt(total(mass[wh]*(vtangential[wh]^2)) $
		/total(mass[wh]))
endfor

plot_oi,rcenter,sqrt(sigmar^2+sigmat^2),psym=-4,xsty=3,ysty=3
oplot,rcenter,sigmat,psym=-4,line=2,color=red
oplot,rcenter,sigmar,psym=-4,line=1,color=green

end
