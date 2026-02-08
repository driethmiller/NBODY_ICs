@dydx

pro plot_derivs,filename,kaz=kaz


  if keyword_set(kax) then begin
     readcol,filename,r,drho_dr,d2rho_dr2,deriv2
     num_drhodr = dydx(r,drho_dr)
     
     window,xsi=1500,ysi=500
     !p.multi=[0,3,1]
     plot,r,drho_dr,psym=4,title='drho_dr',xtitle='r',charsize=3,/xlog,/ylog
     plot,r,d2rho_dr2,psym=4,title='d2rho_dr2',xtitle='r',charsize=3,/xlog,/ylog
     oplot,r,num_drhodr,thick=3,color='0000FF'x
     plot,r,deriv2,psym=4,title='d2rho_dphi2',xtitle='r',charsize=3,/xlog,/ylog
     !p.multi=[0,1,1]
  endif else begin
     readcol,filename,r,rhoQ,psi,drhodphi1,drhodphi2  ;; aka deriv1 and deriv2

     drho_dr = dydx(r,rhoQ)
     dpsi_dr = dydx(r,psi)
     
     ;drho_dpsi = drho_dr / dpsi_dr
     drho_dpsi = dydx(psi,rhoQ)

     num_deriv2 = dydx(psi,drhodphi1)



     window,xsi=1500,ysi=500
     !p.multi=[0,3,1]
     plot,psi,rhoQ,psym=4,title='rhoQ of psi',xtitle='psi',ytitle='rhoQ',charsize=3,/xlog,/ylog,yra=[1.d-20,1.d4]
     plot,psi,drho_dpsi,psym=4,title='drho_dpsi',xtitle='psi',ytitle='deriv1',charsize=3,/xlog,/ylog
     oplot,psi,drho_dpsi,thick=3,color='0000FF'x
     plot,psi,drhodphi2,psym=4,title='drho_dpsi2',xtitle='psi',ytitle='deriv2',charsize=3,/xlog,/ylog
     oplot,psi,num_deriv2,thick=3,color='0000FF'x
     !p.multi=[0,1,1]
  endelse

end
