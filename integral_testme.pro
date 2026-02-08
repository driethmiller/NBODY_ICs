pro integral_testme

npoints=10000

rmax=100.d0
tiny = 1.d-12
r = dindgen(npoints)/(npoints-1) * rmax; + tiny
dr = rmax / double(npoints)

integrand = 4*!dpi*r^2 / ((1+r^2)^(5./2.))

integral=0.d0

for i=0L,npoints-1 do begin
   integral = integral + integrand[i]*dr
endfor

anal_integral = 4*!dpi*rmax^3/(3*(rmax^2+1)^(3./2.))

print,integral,dr
print,'Analytic integral =',anal_integral
plot,r,integrand,/xlog,xra=[1.d-4,1.d2]
end
