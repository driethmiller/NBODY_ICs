pro invertfunction_old,xold,yold,ynew,xnew

; Take y(x) tabulated on a grid of x values and return x(y) tabulated on a
; grid of y values. Uses a simple linear interpolation. This can also be used
; as a utility for interpolation alone. Error trapping is not graceful; code
; simply stops if you run off the end of the table.

ny=n_elements(ynew)
xnew=dblarr(ny)
tiny=1.d-12	; ----- Arbitrary; not guaranteed to work in all applications!

for j=0L,ny-1 do begin
   y=ynew[j]
   diff=y-yold
   wh=where(abs(diff) lt tiny,nwh)
   if (nwh ne 0) then begin
      i=wh[0]
      xnew[j]=xold[i]
   endif else begin
      z=diff*shift(diff,-1)
      wh=where(z le 0.,nwh)
      if(nwh eq 0) then begin
         print,"STOP: Attempt to extrapolate past end of table."
         stop
                                ;crash
      endif
      i=wh[0]
      xnew[j]=xold[i]+(y-yold[i])*(xold[i+1]-xold[i]) $
              /(yold[i+1]-yold[i])
   endelse
endfor

return
end


pro invertfunction,xold,yold,ynew,xnew,plot=plot,suppress=suppress

ny=n_elements(ynew)
xnew=fltarr(ny)
xold=float(xold)
yold=float(yold)
ynew=float(ynew)

; check for monotonic properties
if not keyword_set(suppress) then begin
print,''
print,'Beginning interpolation and inversion:'
print,'yold[first]=',yold[0],'    yold[last]=',yold[n_elements(yold)-1]
is_mono,yold,bad,monoinc,monodec
endif else is_mono,yold,bad,monoinc,monodec,/quiet

if (bad eq 2) then begin
   if not keyword_set(suppress) then print,'Function is not monotonic; cannot perform interpolation.'
   stop
endif

for i=0L,ny-1 do begin
   y=double(ynew[i])
   wh = where(abs(y-yold) eq min(abs(y-yold)),nwh)
   if (nwh eq 0) then begin
      if not keyword_set(suppress) then print,'Found no closest points.  Stopping.'
      plot,xold,yold
      print,'y_attempted =',y
      if (finite(y) eq 0) then XYOuts,0.4,0.5,/normal,'NaN Found!!!',charsize=3,color='0000FF'x
      stop
   endif

   if (nwh eq 2) then begin
      if not keyword_set(suppress) then print,'Found exactly 2 closest points:'
      print,'   Using the average xold value of those points chosen.'
      wh = long(mean(wh))
   endif

   if (nwh gt 2) then begin
      if not keyword_set(suppress) then print,'Found multiple closest points.'
      if (monoinc eq 'yes') then wh = where(xold eq min(xold[wh]))
      if (monodec eq 'yes') then wh = where(xold eq max(xold[wh]))
   endif


   if ((monoinc eq 'yes' and  y gt max(yold))$
      or (monodec eq 'yes' and y lt min(yold))) then begin
      if not keyword_set(suppress) then $
         print,'xnew['+strcompress(i,/remove_all)+']: Right end of table reached.  Extrapolating linearly.'
      j=n_elements(yold)-1
      x1=xold[j-1]
      x2=xold[j]
      y1=yold[j-1]
      y2=yold[j]
      ; y = mx + b
      m = (y2-y1)/(x2-x1)
      b = y1-m*x1
      xnew[i]=(y-b)/m
   endif else if ((monoinc eq 'yes' and y lt min(yold))$
                 or (monodec eq 'yes' and y gt max(yold))) then begin
      if not keyword_set(suppress) then $
         print,'xnew['+strcompress(i,/remove_all)+']: Left end of table reached.  Extrapolating linearly.'
      x1=xold[0]
      x2=xold[1]
      y1=yold[0]
      y2=yold[1]
      ; y = mx + b
      m = (y2-y1)/(x2-x1)
      b = y1-m*x1
      xnew[i]=(y-b)/m
   endif else begin

      yclosest = yold[wh]
;      print,'wh =',wh
      if (y eq yclosest) then begin
         xnew[i]=xold[wh]
         if not keyword_set(suppress) then $
            print,'xnew['+strcompress(i,/remove_all)+']: Interpolation unnecessary, bypassed.'
         goto,BYPASS
      endif else if (monoinc eq 'yes' and y gt yclosest $
          or monodec eq 'yes' and y lt yclosest) then begin
;      print,'case low'
         ylow = yclosest
         yhigh = yold[wh+1]
         xlow = xold[wh]
         xhigh = xold[wh+1]
      endif else begin
;      print,'case high'
         ylow = yold[wh-1]
         yhigh = yclosest
         xlow = xold[wh-1]
         xhigh = xold[wh]
      endelse

      nu = (y-ylow)/(yhigh-ylow)
      if (nu lt 0) then nu=0.d0
      if (nu gt 1) then nu=1.d0

      xnew[i] = xlow*(1-nu) + xhigh*nu

;      print,''
;      print,'i =',i
;      print,'y =',y
;      print,'yclosest =',yclosest
;      print,'ylow =',ylow
;      print,'yhigh =',yhigh
;      print,'xlow =',xlow
;      print,'xhigh =',xhigh
;      print,'Y_chosen =',ynew[i]
;      print,'X_chosen =',xnew[i]
;      wait,1



   endelse
   BYPASS:
;   print,'xnew['+strcompress(i,/remove_all)+'] =',xnew[i]
   if (finite(xnew[i]) ne 1) then begin
      print,'XNEW IS NOT FINITE!'
      print,'i =',i
      print,'y =',y
      print,'yclosest =',yclosest
      print,'ylow =',ylow
      print,'yhigh =',yhigh
      print,'xlow =',xlow
      print,'xhigh =',xhigh
      stop
   endif
endfor

if (keyword_set(plot)) then begin
   window,xsi=700,ysi=500

   xrange_hi=max([xold,xnew])
   xrange_lo=min([xold,xnew])
   yrange_hi=max([yold,ynew])
   yrange_lo=min([yold,ynew])

   plot,xold,yold,psym=4,xra=[xrange_lo,xrange_hi],yra=[yrange_lo,yrange_hi],$
        title='Graphical Confirmation of Inversion and Interpolation',charsize=2
   oplot,xnew,ynew,psym=4,color='0000FF'x,symsize=0.5

   XYOutS,0.2,0.5,/Normal,'White = f(x)',charsize=1.5
   XYOutS,0.2,0.45,/Normal,'Red = x(f)',color='0000FF'x,charsize=1.5

endif
if not keyword_set(suppress) then print,'Inversion complete.'
return
end
