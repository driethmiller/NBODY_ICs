pro polyfit_deriv,x,y,gamma,rhonorm,d1=d1,d2=d2,skiplow=skiplow

xorig = x
yorig = y

n = n_elements(y)

; isolate monotonic part of derivative
diff = shift(y,-1)-y
wh = where(diff gt 0)

percentlow = 0.10
percenthigh = 0.90

; Assume the lowest 5% follows a polynomial (probably x^2 power law)
whlow = where( x-min(x) lt percentlow and diff gt 0)

; Assume the highest 10% follows an exponential
whhigh = where(x ge percenthigh * max(x) and diff gt 0)

;plot,x,y,psym=4,/xlog,/ylog,title='Preparing Regions to Fit...',charsize=1.5
;oplot,x[whlow],y[whlow],color='0000FF'x,psym=4
;oplot,x[whhigh],y[whhigh],color='00FF00'x,psym=4
;readme=''
;read,readme

; ******************************************************************************
; Begin fitting the lower section **********************************************
; ******************************************************************************
low = where(x-min(x) le percentlow)
if keyword_set(skiplow) then begin
   whhigh = where(diff gt 0)
   goto,skiplowfit
endif

diff = shift(x,-1)-x
wh = where(diff[low] ge 0)
n = n_elements(wh)
xlo = x[wh[10:n-1]]
ylo = y[wh[10:n-1]]

ylo_orig = ylo
ylo = alog10(ylo)

;plot,xlo,ylo,psym=4

get_b,xlo,ylo,b,m
A = [b,m,1,0,0]
fitA = [1,1,1,0,0]

weights = 1./xlo
ylofit = curvefit(xlo,ylo,weights,A,sigma,fitA=fitA,FUNCTION_NAME='polynom',chisq=chisq,$
                  iter=1000,itmax=1000,tol=1.d-30)

Anum = n_elements(A)

;oplot,xlo,ylofit,color='0000FF'x,thick=2
y[low] = 10^(A[0] + A[1]*x[low]^(A[2]))

BB = A
Bnum = Anum
bchi = chisq

print,''
print,'Lower Fit:'
for i=0,Anum-1 do print,'a'+strcompress(i,/remove_all)+' = ',A[i]
print,'Lower fit Chisq / DOF = ',chisq
print,''

;plot,x[low],y[low],psym=4
;oplot,x[low],ylowfit,color='0000FF'x
;stop

skiplowfit:
; *********************************************************************************
; Begin fitting the upper section *************************************************
; *********************************************************************************

xhi = x[whhigh]
yhi = y[whhigh]

yhi = alog10(yhi)

get_b,xhi,yhi,b,m

A = [ -48.535991, 45.988804, 0.060873747, 2.7165166, 0.16571005]
weights = replicate(1.d0,n_elements(x))

if (gamma ge 2) then begin
   A=[m,b,1,0,0]
   fitA=[1,1,0,0,0]
endif else if gamma eq 0 then begin
   A = [m,b,1,0,0]
   fitA = [1,1,1,0,0]
endif else if keyword_set(d1) then begin
   yhi = 10^yhi
   D = 4*!dpi*rhonorm/((3.-gamma)*(2.-gamma))
   C = max(xhi)
   A = [D, gamma, rhonorm, C]
   fitA = [0,0,0,1]

   yfit = mod_curvefit(xhi,yhi,weights,A,sigma,FUNCTION_NAME='d1',chisq=chisq,$
                iter=20000L,itmax=20000L,fitA=fitA,yerror=yerr,/double,tol=1.d-15)
   goto,afterfit

endif

yfit = mod_curvefit(xhi,yhi,weights,A,sigma,FUNCTION_NAME='polynom',chisq=chisq,$
                iter=20000L,itmax=20000L,fitA=fitA,yerror=yerr,/double,tol=1.d-15)

afterfit:
Anum = n_elements(A)

if keyword_set(skiplow) then goto,upfit
print,'Lower Fit:'
for i=0,Bnum-1 do print,'a'+strcompress(i,/remove_all)+' = ',BB[i]
print,'Lower fit Chisq / DOF = ',bchi
print,''

upfit:
print,'Upper Fit:'
for i=0,Anum-1 do print,'a'+strcompress(i,/remove_all)+' = ',A[i]
print,'Upper fit Chisq / DOF = ',chisq
print,''
if chisq gt 0.01 then begin
   print,'****** WARNING WARNING WARNING *****:'
   print,'I am not very good at fitting this model.'
   print,''
endif

wh = where(xorig gt min(xhi))

if keyword_set(d1) then begin
   F = rhonorm/D * (-gamma/(2.-gamma)) * ((A[3]-xorig)/D)^(-2./(2-gamma))
   y[wh] = F[wh]
endif else begin
   n = n_elements(xhi)
   diff = xhi[n-1]-xhi[n-2]
   maxx = max(xorig)+diff
   F = A[0] + A[1]*xorig^(A[2]) + A[3]*(1/(maxx-xorig))^(A[4])
   y[wh] = 10^(F[wh])
endelse

if keyword_set(skiplow) then begin
   wh = where(xorig le min(xhi))
   y[wh] = 10^(F[wh])
endif

window,xsi=1500,ysi=700
!p.multi=[0,2,1]
plot,xorig,yorig,/ylog,/xlog,title='Fit Results',charsize=1.5,psym=3,symsize=2,$
     xtitle='psi',ytitle='deriv'
oplot,x[low],y[low],color='0000FF'x,thick=2
oplot,xhi,10^(yfit),color='00FF00'x,thick=2

;y = smooth(y,10,/nan,/edge_truncate)

print,'Checking monotonicity:'
is_mono,y,bad
print,''
spawn,'rm gamma.dat'

plot,x,y,/ylog,/xlog,psym=4,title='CORRECTED derivative',xtitle='psi',ytitle='deriv',charsize=1.5
oplot,x[low],y[low],color='0000FF'x,thick=3
oplot,xhi,10^(yfit),color='00FF00'x,thick=3

!p.multi=[0,1,1]

if bad eq 2 then begin
   wh = where(shift(y,-1)-y lt 0)
   oplot,x[wh],y[wh],psym=4,color='0FC0FC'x,symsize=4
   ;stop
endif

print,'ENTER to continue or Q to stop.'
readme=''
read,readme
if readme eq 'q' then stop
end


