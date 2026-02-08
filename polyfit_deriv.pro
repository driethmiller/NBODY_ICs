@fit_functions

pro polyfit_deriv,x,y,gamma,rhonorm,d1=d1,d2=d2,skipconfirm=skipconfirm

; Note: this program uses a procedure called "mod_curvefit", which is
; identical to the built-in IDL routine "curvefit", except that
; it has been modified with print statements and some less
; stringent tolerances.

xorig = x
yorig = y

n = n_elements(y)

; isolate monotonic part of derivative
diff = shift(y,-1)-y
wh = where(diff gt 0)

percentlow = 0.95
percenthigh = 0.95

; Assume the lowest 5% follows a polynomial (probably x^2 power law)
whlow = where( x-min(x) lt percentlow and diff gt 0)

; Assume the highest 5% follows the small-r potential approximation
whhigh = where(x ge percenthigh * max(x) and diff gt 0)

; ******************************************************************************
; Begin fitting the lower section **********************************************
; ******************************************************************************
low = where((x-min(x))/min(x) le percentlow)

diff = shift(x,-1)-x
wh = where(diff[low] ge 0)
n = n_elements(wh)
xlo = x[wh[10:n-1]]
ylo = y[wh[10:n-1]]

ylo_orig = ylo
ylo = alog10(ylo)

get_b,xlo,ylo,b,m
A = [b,m,1,0,0]
fitA = [1,1,1,0,0]

weights = 1./xlo
ylofit = curvefit(xlo,ylo,weights,A,sigma,fitA=fitA,FUNCTION_NAME='polynom',chisq=chisq,$
                  iter=1000,itmax=1000,tol=1.d-30)

Anum = n_elements(A)

BB = A
Bnum = Anum
bchi = chisq

print,''
print,'Lower Fit:'
for i=0,Anum-1 do print,'a'+strcompress(i,/remove_all)+' = ',A[i]
print,'Lower fit Chisq / DOF = ',chisq
print,''

; *********************************************************************************
; Begin fitting the upper section *************************************************
; *********************************************************************************

xhi = x[whhigh]
yhi = y[whhigh]
badx = intarr(1)

; remove y entries <= 0 from array to be fitted
n=n_elements(xhi)
for i=0,n-1 do begin
   first=0
   last=n-1
   if yhi[i] le 0 then begin
      CASE i OF
         first: yhi = yhi[1:*]
         last: yhi = yhi[0:last-1]
         ELSE: yhi = [yhi[0:i-1],yhi[i+1:last]]
      endcase
      badx = [badx,i]
   endif
endfor

if n_elements(badx) gt 1 then begin
   badx = badx[1:*] ; the first element of badx is zero, regardless.
; remove corresponding x array entries
   xindex = indgen(n)
   xofy = setdifference(xindex,badx)
   xhi = xhi[xofy]
endif

n=n_elements(xhi)
diffx = xhi[n-1]-xhi[n-2]

get_b,xhi,yhi,b,m

weights = replicate(1.d0,n_elements(x))

if (gamma ge 2) then begin
   yhi = alog10(yhi)
   get_b,xhi,yhi,b,m
   A=[b,m,1,0,0]
   fitA=[1,1,0,0,0]
   yfit = mod_curvefit(xhi,yhi,weights,A,sigma,FUNCTION_NAME='polynom',chisq=chisq,$
                       iter=20000L,itmax=20000L,fitA=fitA,yerror=yerr,/double,tol=1.d-15)
   yfit = 10^yfit
   n = n_elements(xhi)
   diff = xhi[n-1]-xhi[n-2]
   maxx = max(xorig)+diff
   F = 10^(A[0] + A[1]*xorig^(A[2]) + A[3]*(1/(maxx-xorig))^(A[4]))

endif else if gamma eq 0 then begin
   yhi = alog10(yhi)
   get_b,xhi,yhi,b,m
   A = [b,m,1,0,0]
   fitA = [1,1,1,0,0]
   if finite(total(yhi)) eq 0 then stop
   yfit = mod_curvefit(xhi,yhi,weights,A,sigma,FUNCTION_NAME='polynom',chisq=chisq,$
                       iter=20000L,itmax=20000L,fitA=fitA,yerror=yerr,/double,tol=1.d-15)
   yfit = 10^yfit
   n = n_elements(xhi)
   diff = xhi[n-1]-xhi[n-2]
   maxx = max(xorig)+diff
   F = 10^(A[0] + A[1]*xorig^(A[2]) + A[3]*(1/(maxx-xorig))^(A[4]))

endif else if keyword_set(d1) then begin
   D = 4*!dpi*rhonorm/((3.-gamma)*(2.-gamma))
   C = max(xhi) + .001
   A = [D, gamma, rhonorm, C]
   fitA = [1,1,1,1]
   
   yfit = mod_curvefit(xhi,yhi,weights,A,sigma,FUNCTION_NAME='d1',chisq=chisq,$
                       iter=20000L,itmax=20000L,fitA=fitA,yerror=yerr,/double,tol=1.d-15)
   
   F = rhonorm/D * (gamma/(2.-gamma)) * ((A[3]-xorig)/D)^(-2./(2-gamma))
   
endif else if keyword_set(d2) then begin
   D = 4*!dpi*rhonorm/((3.-gamma)*(2.-gamma))
   C = max(xhi) + .001
   A = [D, gamma, rhonorm, C]
   fitA = [1,1,1,1]
 
   yfit = mod_curvefit(xhi,yhi,weights,A,sigma,FUNCTION_NAME='d2',chisq=chisq,$
                       iter=20000L,itmax=20000L,fitA=fitA,yerror=yerr,/double,tol=1.d-15)

   F = rhonorm/D^2 * (2.*gamma/(2.-gamma)^2) * ((C-X)/D)^((gamma-4.)/(2-gamma))

endif

wh = where(xorig gt min(xhi))
y[wh] = F[wh]
y = smooth(y,10,/nan,/edge_truncate)

Anum = n_elements(A)

print,''
print,'Lower Fit:'
for i=0,Bnum-1 do print,'a'+strcompress(i,/remove_all)+' = ',BB[i]
print,'Lower fit Chisq / DOF = ',bchi
print,''

print,'Upper Fit:'
for i=0,Anum-1 do print,'a'+strcompress(i,/remove_all)+' = ',A[i]
print,'Upper fit Chisq / DOF = ',chisq
print,''
if chisq gt 0.01 then begin
   print,'****** WARNING WARNING WARNING *****:'
   print,'I am not very good at fitting this model.'
   print,''
endif

window,xsi=1500,ysi=700,xpos=1500,ypos=300
!p.multi=[0,2,1]
plot,xorig,yorig,/ylog,/xlog,title='Fit Results',charsize=1.5,psym=3,symsize=2,$
     xtitle='psi',ytitle='deriv'
oplot,x[low],y[low],color='0000FF'x,thick=2
oplot,xhi,yfit,color='00FF00'x,thick=2

print,'Checking monotonicity:'
is_mono,y,bad
print,''
spawn,'rm gamma.dat'

plot,x,y,/ylog,/xlog,psym=4,title='CORRECTED derivative',xtitle='psi',ytitle='deriv',charsize=1.5,$
     yra=[min(y),max(y)]
;oplot,x[low],y[low],color='0000FF'x,thick=3
;oplot,xhi,yfit,color='00FF00'x,thick=3

!p.multi=[0,1,1]

if bad eq 2 then begin
   wh = where(shift(y,-1)-y lt 0)
   oplot,x[low],y[low],color='0000FF'x,thick=3
   oplot,xhi,yfit,color='00FF00'x,thick=3                 
   oplot,x[wh],y[wh],psym=4,color='0FC0FC'x,symsize=4
   ;stop
endif

if keyword_set(skipconfirm) then goto,finish
print,'ENTER to continue or Q to stop.'
readme=''
read,readme
if readme eq 'q' then stop

finish:
end


