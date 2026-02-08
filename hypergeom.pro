pro hypergeom,A,B,C,x,f

; returns the hypergeometric function 2F1(A,B;C;x)

f = 1.d0

iter=15

for j=0,iter do begin
   f = f + GAMMA(A+j+1)*GAMMA(B+j+1)*GAMMA(C) / (GAMMA(A)*GAMMA(B)*GAMMA(C+j+1)*FACTORIAL(j))*x^j
endfor

end
