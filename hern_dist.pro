pro hern_dist,bigQ,totmass,raniso,df_hern

; Hernquist 1990 ApJ 356:359 

a = 1.d0
G = 1.d0
M = totmass

q = sqrt(a*bigQ/(G*M))
vg = sqrt(G*M/a)

df_hern = M / (8.*sqrt(2)*!dpi^3*a^3*vg^3) * 1/(1-q^2)^(5./2.) * $
     (3 * asin(q) + q*sqrt(1-q^2) * (1-2*q^2)*(8*q^4 - 8*q^2 - 3)) + $
     M / (sqrt(2)*!dpi^3*a^3*vg^3) * a^2/raniso^2 * q*(1-2*q^2)

openw,2,'hern_distfunc.dat'
for i=0L,n_elements(q)-1 do printf,2,format='(e21.13,e21.13)',df_hern[i],bigQ[i]
close,2

is_mono,df_hern


end

