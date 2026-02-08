pro fitme

x = dindgen(1000)/999. * 10

rand = randomu(seed,n_elements(x))
y = exp(x)

wh = where(x ge 0.8*max(x))
xwh = x[wh]
ywh = y[wh]

plot,x,y,psym=4,/xlog,/ylog
oplot,xwh,ywh,psym=4,color='00FF00'x

weights = replicate(1.d0,n_elements(x))
A = [1,1,1,1]
yfit = curvefit(xwh,ywh,weights,A,sigma,fitA=fitA,FUNCTION_NAME='poly_exp',chisq=chisq,$
                  iter=1000,itmax=1000)

Anum = n_elements(A)
for i=0,Anum-1 do print,'a'+strcompress(i,/remove_all)+' = ',A[i]
print,'Lower fit Chisq / DOF = ',chisq

oplot,xwh,yfit,color='0000FF'x,thick=2

end
