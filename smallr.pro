pro smallr,r,rho,psi

wh = where(r lt 0.1)

r = r[wh]
rho = rho[wh]
psi = psi[wh]

window,xsi=700,ysi=1000
!p.multi = [0,1,3]

plot,r,psi,title='Psi of r',charsize=3,/xlog,psym=4
plot,r,rho,title='Rho of r',charsize=3,/xlog,psym=4
plot,r,r

!p.multi = [0,1,1]

end
