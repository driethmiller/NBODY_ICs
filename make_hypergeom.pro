pro make_hypergeom,alpha,beta,gamma,hyp2x,F2,hyp4x,F4,hpyMx,FM

a = 0.5d0
b2 = 2.d0-beta
b4 = 4.d0-beta
c = 1.5d0
x0 = 0.0d0
dx = 0.00001d0
n = 99999

hyp2x=dblarr(n)
hyp4x=dblarr(n)

spawn,'$NBODYHOME/hyper.x -a '+strcompress(a)+$
      ' -b '+strcompress(b2)+$
      ' -c '+strcompress(c)+$
      ' -x '+strcompress(x0)+$
      ' -n '+strcompress(n)+$
      ' -dx '+strcompress(dx)+$
      ' > hypergeom2.dat'

spawn,'$NBODYHOME/hyper.x -a '+strcompress(a)+$
      ' -b '+strcompress(b4)+$
      ' -c '+strcompress(c)+$
      ' -x '+strcompress(x0)+$
      ' -n '+strcompress(n)+$
      ' -dx '+strcompress(dx)+$
      ' > hypergeom4.dat'

print,''
print,'Reading in hypergeometric tables...'
readcol,'hypergeom2.dat',format='d,d,d,d,d',hyp2x,a,b,c,F2,/silent
readcol,'hypergeom4.dat',format='d,d,d,d,d',hyp4x,a,b,c,F4,/silent
print,'Done.'

for i=1L,n-1 do begin
   hyp2x[i]=hyp2x[i-1]+dx
   hyp4x[i]=hyp4x[i-1]+dx
endfor

end




pro make_hypergeom_basic,filename,A,B,C,x0,dx,n,hypX,F

hypX = dblarr(n)
spawn,'$NBODYHOME/hyper.x -a '+strcompress(A)+$
      ' -b '+strcompress(B)+$
      ' -c '+strcompress(C)+$
      ' -x '+strcompress(x0)+$
      ' -n '+strcompress(n)+$
      ' -dx '+strcompress(dx)+$
      ' > '+filename

print,''
print,'Reading in hypergeometric tables...'
readcol,filename,format='d,d,d,d,d',hypX,Aparam,Bparam,Cparam,F,/silent
print,'Done.'

for i=1L,n-1 do begin
   hypX[i]=hypX[i-1]+dx
endfor

end
