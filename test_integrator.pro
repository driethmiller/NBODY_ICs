pro test_integrator,dt0,nsteps,err,drag=drag_coef

  ; use simple harmonic oscillator as test caste
  ; F = -kx

  x = dblarr(nsteps+1)
  v = dblarr(nsteps+1)
  a = dblarr(nsteps+1)
  dt = dblarr(nsteps+1)
  t = dblarr(nsteps+1)

;  k = 0.0039478417604358d0      ; spring constant
  k = 0.004d0
  mass = 1.d0                      ; bob mass

  x[0] = 10                     ; ICs: you pulled back the mass to xpos 10
  v[0] = 0                      ;      and are holding it at rest.
  a[0] = -k * x[0] / mass       ; S.H.O. force law
  dt[0] = dt0
  t[0] = 0
  
  ;  Press method requires two points to start.  We'll evolve 
  ;  known force law to get the next point.
  x[1] = x[0] + v[0]*dt[0] + 0.5*a[0]*dt[0]^2
  v[1] = v[0] + a[0]*dt[0]
  a[1] = -k * x[1] / mass
  a[1] -= drag_coef * v[1]
  dt[1] = dt0
  t[1] = dt0

  ; Now we can implement the Press integration.
  for i=1,nsteps-1 do begin
     v[i+1] = (x[i]-x[i-1])/dt[i-1] + a[i]*(dt[i] + dt[i-1]/2)
     if finite(drag_coef) then begin
        a_drag = - drag_coef * v[i+1]
        a[i] += a_drag
     endif


     x[i+1] = x[i] + (x[i]-x[i-1])*dt[i]/dt[i-1] + a[i]*dt[i]*(dt[i]+dt[i-1])/2
     a[i+1] = -k * x[i+1] / mass
     dt[i+1] = dt0
     t[i+1] = t[i]+dt[i]
     
  endfor

  Amp = x[0]
  w0 = sqrt(k/mass) ; angular frequency
  phase = 0  ; ICs define phase shift of 0x

  ; Known x,v,a for simple harmonic oscillator
  ;x_theory = Amp * cos(w0*t+phase)
  ;v_theory = Amp * w0 * (-sin(w0*t+phase))
  ;a_theory = - Amp * w^2 * cos(w0*t+phase)

  ; For UNDERDAMPED S.H.O. (require w0^2 > beta^2)
  beta = drag_coef/(2*mass)
  if (w0^2 le beta^2) then begin
     print,'NOT UNDERDAMPED SYSTEM! need b^2 < ',4*k
     stop
  endif else w1 = sqrt(w0^2-beta^2)
  x_theory = Amp * exp(-beta*t) * cos(w1*t-phase)
  v_theory = Amp * exp(-beta*t) * (-beta*cos(w1*t-phase)$
                                   -w1*sin(w1*t-phase))
  a_theory =  Amp * exp(-beta*t) * ((beta^2-w1^2)*cos(w1*t-phase)$
                                    +2*beta*w1*sin(w1*t-phase))


  window,xsi=700,ysi=1000,xpos=1500,ypos=100
  !p.multi = [0,1,3]
  plot,t,x,psym=4,title='Position',xtitle='t',ytitle='x',charsize=3,yra=[-10,10]
  oplot,t,x_theory,color='0000FF'x,thick=2

  plot,t,v,psym=4,title='Velocity',xtitle='t',ytitle='v',charsize=3,yra=[-1,1]
  oplot,t,v_theory,color='0000FF'x,thick=2

  plot,t,a,psym=4,title='Acceleration',xtitle='t',ytitle='a',charsize=3,yra=[-.06,.06]
  oplot,t,a_theory,color='0000FF'x,thick=2

  !p.multi= [0,1,1]

;  err=abs(x[nsteps]-x_theory[nsteps])
;  err=abs(v[nsteps]-v_theory[nsteps])

  err = sqrt(total((v-v_theory)^2)/(double(nsteps+1)))

  ;print,err,dt0

end



pro drag_wrapper,drag_coef

  openw,1,'ordertest.dat'
  test_integrator,.25,2000,err,drag=drag_coef
  printf,1,err,.25
  wait,1

  test_integrator,.5,1000,err,drag=drag_coef
  printf,1,err,.5
 wait,1
 test_integrator,1,500,err,drag=drag_coef
  printf,1,err,1
 wait,1
 test_integrator,2,250,err,drag=drag_coef
  printf,1,err,2
 wait,1
 test_integrator,4,125,err,drag=drag_coef
  printf,1,err,4
 wait,1
 test_integrator,5,100,err,drag=drag_coef
  printf,1,err,5
 wait,1
 test_integrator,10,50,err,drag=drag_coef
  printf,1,err,10
  close,1
end




  

