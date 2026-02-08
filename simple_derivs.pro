@dydx
@num_derivs
@fit_functions

pro simple_derivs,r,rhoQ,psi,rvir,deriv1,deriv2

  invertfunction_old,psi,r,rvir,psi_rvir

  window,xsi=1500,ysi=500
  !p.multi=[0,3,1]

  plot,psi,rhoQ,psym=4,title='rhoQ of psi',xtitle='psi',ytitle='rhoQ',charsize=3,$
       /ylog,/xlog

  oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x

  print,'Using simple numerical derivatives.'

  x = psi
  y = (rhoQ)
  midx = psi_rvir[0]
  wh = where( abs(x-midx)/abs(midx)  le 0.8 ,nwh)
  x = x[wh]
  y = y[wh]
  
  y = smooth(y,50,/nan,/edge_truncate)

  ;A = [-6,50]
  ;fitA = [1,1]
  ;weights = x/x
  ;fit = linfit(x,y,chisq=chisq,/double)
  ;d1_fit = 10^(fit[0] + fit[1]*x)

  ;rhoQ[wh] = y

  rhoQ = smooth(rhoQ,30,/nan,/edge_truncate)

  ;oplot,x,d1_fit,color='00FF00'x,thick=3
  ;stop

;  drhoQ_dpsi = dydx(psi,rhoQ)
;  d1 = dydx(psi,rhoQ)
  d1 = num_derivs(psi,rhoQ)
  deriv1 = smooth(d1,20,/nan,/edge_truncate)

  ;; Test to make sure we can recover rhoQ of psi.
  rhoQQ = num_int(psi,deriv1,rhoQ[0])
  oplot,psi,rhoQQ,color='0000FF'x,thick=3

;  x = alog10(psi)
;  y = alog10(deriv1)
;  midx = median(x)
;  wh = where( abs(x-midx)/abs(midx)  le 0.5 ,nwh)

;  A = [-5,0,-3,-1,1]
;  fitA = [1,1,1,1,1]
;  weights = replicate(1,n_elements(y))
;  fit = mod_curvefit(x[wh],y[wh],weights,A,sigma,fitA=fitA,FUNCTION_NAME='polynom3',$
;                 chisq=chisq,iter=10000L,itmax=10000L,tol=1.d-50)

;  d1_fit = 10^(A[0] + A[1]* (psi[wh]+A[2]) + A[3]*(psi[wh]+A[2])^2 + A[4]*(psi[wh]+A[2])^3)

  plot,psi,deriv1,psym=4,title='drho_dpsi',xtitle='psi',ytitle='deriv1',charsize=3,$
       /xlog,/ylog,yra=[1.d-10,1.d4]
  ;oplot,psi[wh],d1_fit,thick=3,color='00FF00'x

  oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x

;  d2 = dydx(psi,deriv1)
  d2 = num_derivs(psi,deriv1)
  deriv2 = smooth(d2,20,/nan,/edge_truncate)

  plot,psi,deriv2,psym=4,title='d2rho_dpsi2',xtitle='psi',ytitle='deriv2',charsize=3,$
       /xlog,/ylog,yra=[1.d-10,1.d4]

  oplot,replicate(psi_rvir,2),[1.d-20,1.d20],color='00FF00'x

  print,'Monotonicity of drhoQ_dpsi?'
  is_mono,deriv1
  print,''
  print,'Monotonicity of d2rhoQ_dpsi2?'
  is_mono,deriv2
  print,''

  print,'Minima:'
  print,'d1:',min(deriv1)
  print,'d2:',min(deriv2)

  openw,4,'derivs.dat'
  for i=0,n_elements(psi)-1 do begin
     printf,4,r[i],rhoQ[i],psi[i],deriv1[i],deriv2[i]
  endfor
  close,4

  !p.multi=[0,1,1]
  stop

end
