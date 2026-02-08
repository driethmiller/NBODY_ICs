pro compare_derivs,modelname,psplot=psplot

readcol,'derivs.dat',format='d,d,d',psi,d1,d2
print,'Enter comparison deriv file:'
compfile=''
read,compfile
readcol,compfile,format='d,d,d',comp_psi,compd1,compd2

if (keyword_set(psplot)) then begin
   set_plot,'ps'
   device,file='derivs.eps',/encapsulated,/color
   loadct,39
endif else window,xsi=1500,ysi=700,xpos=1500,ypos=300

!p.multi=[0,2,1]
!y.omargin=[2,4]
plot,psi,d1,/xlog,/ylog,title='First Derivative',xtitle='psi',ytitle='drhoQ/dpsi',$
     charsize=1.5,psym=4

if keyword_set(psplot) then begin
   oplot,comp_psi,compd1,color=254,psym=4,symsize=0.3
   XYOutS,0.5,0.9,/normal,modelname,alignment=0.5,charsize=2
   XYOutS,0.5,0.1,alignment=0.5,/normal,'black = generic derivative',charsize=1
   XYOutS,0.5,0.07,alignment=0.5,/normal,'red = known derivative',charsize=1,color=254
endif else begin
   oplot,comp_psi,compd1,color='0000FF'x,thick=2
   XYOutS,0.1,0.85,/normal,'white = generic derivative',charsize=1.5
   XYOutS,0.1,0.8,/normal,'red = known derivative',charsize=1.5,color='0000FF'x
endelse

plot,psi,d2,/xlog,/ylog,title='Second Derivative',xtitle='psi',ytitle='d2rhoQ/dpsi2',$
     charsize=1.5,psym=4
if keyword_set(psplot) then begin
   oplot,comp_psi,compd2,color=254,psym=4,symsize=0.3
endif else oplot,comp_psi,compd2,color='0000FF'x,thick=2

!p.multi=[0,1,1]


if (keyword_set(psplot)) then begin
   device,/close
   set_plot,'x'
endif
end
