pro prec_plot,r,phi,deriv1,full=full

readcol,'precision.dat',format='d,d,d,d,dd,',clogr,cr,cpsi,cd1,cM,crhoQ

window,1,xsi=800,ysi=500
plot,phi,deriv1,psym=4,xra=[1.00014,1.0001501],yra=[1.19358,1.19367],ystyle=1,xstyle=1,$
     title='drhodpsi vs psi',xtitle='psi',ytitle='drhodpsi',charsize=1.5
oplot,cpsi,cd1,psym=4,color='0000FF'x                                                 
XYOutS,.8,.2,/normal,'White = IDL',charsize=1.5
XYOutS,.8,.15,/normal,'Red = C',color='0000FF'x,charsize=1.5

if (keyword_set(full)) then begin
window,2,xsi=800,ysi=500
plot,phi,deriv1,ystyle=1,xstyle=1,$
     title='drhodpsi vs psi',xtitle='psi',ytitle='drhodpsi',charsize=1.5
oplot,cpsi,cd1,color='0000FF'x
XYOutS,.8,.2,/normal,'White = IDL',charsize=1.5
XYOutS,.8,.15,/normal,'Red = C',color='0000FF'x,charsize=1.5
endif

end

