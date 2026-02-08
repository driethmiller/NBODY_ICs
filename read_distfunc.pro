pro read_distfunc

readcol,'distfunc.dat',df,q

wh = where(finite(df))
f = df[wh]
q = q[wh]

dq = q - shift(q,1)
dq[0] = dq[1]
sum=0

for i=0L,n_elements(f)-1 do sum = sum + f[i]*dq[i]
norm = 1.d0/sum

norm_f = 0.05 * f * norm

plot,q,f,xtitle='q',ytitle='f(q)',/ylog
;oplot,q,norm_f

end
